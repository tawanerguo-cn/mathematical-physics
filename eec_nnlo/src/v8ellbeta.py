"""Three-axis Chebyshev product integration, analytic in epsilon around the physical dimension."""
from v8elltensor import np,sample,root,assemble,tensor,log,json
from scipy.special import loggamma
def beta_grid(n,a,b):
    theta=(np.arange(n)+.5)*np.pi/n
    m=[1,(a-b)/(a+b)]
    for j in range(1,n-1):
        m.append((2*(a-b)*m[j]+(j-a-b)*m[j-1])/(j+a+b))
    w=(1+2*np.cos(theta[:,None]*np.arange(1,n))@np.array(m[1:]))/n
    assert abs(sum(w)-1)<1e-12
    return (np.cos(theta)+1)/2,w

def measure(n,l,k,e):
    z,S,r,q,_=sample()
    def val(a):return int(a.p)/int(a.q)
    z,S=map(val,[z,S]);r=np.array(list(map(val,r)));q=np.array(list(map(val,q)))
    T=z*S/(1-z+z*S);d=r*q/T
    u,w,y=np.sqrt(d);s=np.sqrt((1-T)/T)
    a,b,c,f=sorted([(u-w)**2,(u+w)**2,(s-y)**2,(s+y)**2])
    X,wt=beta_grid(l,.5-e,.5-e)
    t=b+(c-b)*X
    def B(a):return np.exp(2*loggamma(a)-loggamma(2*a))
    wt=wt*(c-b)**(-2*e)*B(.5-e)*t**e*((t-a)*(f-t))**(-.5-e)
    v,wv=beta_grid(n,1-2*e,1-2*e)
    wv=wv*B(1-2*e)
    Y,wy=beta_grid(k,.5,-e)
    Y=np.r_[np.sqrt(Y),-np.sqrt(Y)]
    wy=np.tile(wy,2)/2
    t=np.repeat(t,len(Y))
    p=(t+d[0]-d[1])/2;g=(s*s-t-d[2])/2
    x=(r[0]*q[2]+r[2]*q[0])/T-2*p*g/t+2*np.tile(Y,l)*np.sqrt((d[0]-p*p/t)*(d[2]-g*g/t))
    h=(1-r[2])*(1-q[2])/T-t
    v=np.tile(v,len(t))
    H=1-z*(1-S)*(1-v)
    V=v**2*(1-v)**2*H**(-3+2*e)
    a=(1-S)*v;b=(1-S)*(1-z*(1-S))*(1-v)/H
    c=z*(1-S)**2*v*(1-v)/H
    G=[c]+[a*u for u in r]+[b*u for u in q]+[np.repeat(S*u,n) for u in (h,x,1-h-x)]
    return V*np.kron(np.kron(wt,wy),wv),np.array(G)

if __name__=='__main__':
    base=assemble()
    ref=json.loads((root/'results/v8elleps.json').read_text())['tests'][-1]['weight_and_azimuth']
    tests=[]
    for n,l,k in [(14,20,6),(24,32,12)]:
        e=1j*1e-20
        w,s=measure(n,l,k,e)
        J=tensor(base,w.imag/e.imag,s)
        delta=max(abs(J[c]-ref[c])/(1+abs(ref[c])) for c in J)
        log(n,l,k,J,delta)
        tests.append(dict(n=n,l=l,k=k,derivative=J,scaled_difference=delta))
        (root/'results/v8ellbeta.json').write_text(json.dumps(tests,indent=1)+'\n')
