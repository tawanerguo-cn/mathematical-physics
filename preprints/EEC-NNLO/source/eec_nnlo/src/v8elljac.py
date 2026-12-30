"""Independent one-sided derivative of the twisted measure, without epsilon expansion of its weights."""
from v8elltensor import np,sample,root,assemble,integrate,tensor,log,json
from scipy.special import roots_jacobi
def angular(n,l,k,e):
    assert e<0
    z,S,r,q,_=sample()
    def val(a):return int(a.p)/int(a.q)
    z,S=map(val,[z,S]);r=np.array(list(map(val,r)));q=np.array(list(map(val,q)))
    T=z*S/(1-z+z*S);d=r*q/T
    u,w,y=np.sqrt(d);s=np.sqrt((1-T)/T)
    a,b,c,f=sorted([(u-w)**2,(u+w)**2,(s-y)**2,(s+y)**2])
    x,wt=roots_jacobi(l,-.5-e,-.5-e)
    t=(b+c+(c-b)*x)/2
    wt*=((c-b)/2)**(-2*e)*t**e*((t-a)*(f-t))**(-.5-e)
    v,wv=roots_jacobi(n,-2*e,-2*e)
    v=(v+1)/2;wv*=2**(4*e-1)
    Y,wy=roots_jacobi(k,-1-e,-1-e)
    wy/=wy.sum()
    t=np.repeat(t,k)
    p=(t+d[0]-d[1])/2;g=(s*s-t-d[2])/2
    x=(r[0]*q[2]+r[2]*q[0])/T-2*p*g/t+2*np.tile(Y,l)*np.sqrt((d[0]-p*p/t)*(d[2]-g*g/t))
    h=(1-r[2])*(1-q[2])/T-t
    v=np.tile(v,l*k)
    H=1-z*(1-S)*(1-v)
    V=v**2*(1-v)**2*H**(-3+2*e)
    a=(1-S)*v;b=(1-S)*(1-z*(1-S))*(1-v)/H
    c=z*(1-S)**2*v*(1-v)/H
    G=[c]+[a*u for u in r]+[b*u for u in q]+[np.repeat(S*u,n) for u in (h,x,1-h-x)]
    return V*np.kron(np.kron(wt,wy),wv), np.array(G)
if __name__=='__main__':
    base=assemble()
    n,l,k=20,28,14
    h=.001
    vals=[integrate(base,n,l)]
    for i in range(1,5):
        vals.append(tensor(base,*angular(n,l,k,-i*h)))
        log('epsilon',-i*h,vals[-1])
    J={c:sum(a*row[c] for a,row in zip((25,-48,36,-16,3),vals))/(12*h) for c in vals[0]}
    log('measure derivative',J)
    out=dict(n=n,l=l,k=k,step=h,unexpanded_weight_values=vals,weight_and_azimuth=J)
    (root/'results/v8elljac.json').write_text(json.dumps(out,indent=1)+'\n')
