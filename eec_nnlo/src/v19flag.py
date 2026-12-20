"""Strongly ordered angular flag. Compare five-parton CDR traces BEFORE energy integration."""
import v19forest as raw
from v19forest import T,gamma,edges,np,root,json
from itertools import product
def hard(P,r,i):
    # spectator pair mass 1. cluster at stereographic coordinate (r,0).
    a=P*r*r; d=P; s=1+a+d
    w=6*a*d/((a+d)*(1+a)*(1+d))
    def tree(x,y,z):return (2*x*s+y*y+z*z)/(y*z)
    return w*P**2/s**3*(tree(1,a,d) if i else tree(a,d,1)+tree(d,a,1))
def predict(v,r,F,N,f):
    def E(x):return np.exp(-gamma*x)
    def X(x):return x*(1-x)
    def pair(i,x):
        if i:return [(1,1,N*(1-X(x))**2),(0,0,f*(1-2*X(x))*X(x))]
        return [(0,1,F*x*(1+x*x))]
    def avg(i,x):return sum(w for y in (x,1-x) for j,k,w in pair(i,y))/2
    c=[2*F,2*N]
    R=U=L=D=O=T(0)
    for i in (0,1):
        for a,d,t in (v,v[[1,0,2]]):
            z=a/(a+d)
            p=a+d+t;x=(a+d)/p
            for j,k,w in pair(i,x):
                R+=hard(p,r,i)*w*avg(j,z)
            for j,k,w in pair(i,1-x):
                R+=hard(p,r,i)*w*avg(k,z)
            y=a/(a+t)
            for j,k,w in pair(i,y):U+=hard(a+t,r,i)*w*c[j]*E(d/a)
            for j,k,w in pair(i,1-y):U+=hard(a+t,r,i)*w*c[k]*E(d/a)
            for j,k,w in pair(i,z):
                L+=hard(a+d,r,i)*w/2*((c[i]+c[j]-c[k])*E(t/a)+(c[i]+c[k]-c[j])*E(t/d))
            D+=hard(a,r,i)*c[i]**2*E((d+t)/a)+hard(t,r,i)*c[i]*avg(1,z)*E((a+d)/t)
            O+=hard(a,r,i)*c[i]*((2*c[i]-N)*E((d+t)/a)+N*E(d/a+t/d))
            O+=hard(t,r,i)*c[i]*2*N*E(a/t+d/a)
    return np.array([R,U+L,D,O],dtype=T)/2
def theory(v,r):
    def p(*args):return predict(v,r,*args)
    a=p(1,0,0);b=p(0,1,0)
    return np.array([a,p(1,1,0)-a-b,b,p(1,0,1)-a,p(0,1,1)-b,0*a]).T
def raw5(v,r,t):
    out=np.zeros((4,6),dtype=T)
    vec=np.array([[1,0],[0,1],[-1,0],[0,-1]],dtype=T)
    for u,w in product(vec,repeat=2):
        y=np.array([[r,0],[r,0],[r,0]],dtype=T)
        y[1]+=t*t*u;y[2]+=t*w
        s=np.zeros((5,5),dtype=T)
        s[3,4]=s[4,3]=1
        s[:3,4]=s[4,:3]=v
        s[:3,3]=s[3,:3]=v*(y*y).sum(1)
        s[:3,:3]=v[:,None]*v[None,:]*((y[:,None,:]-y[None,:,:])**2).sum(2)
        total=s.sum()/2
        out+=raw.eval5(s/total,T(0))[:4]*total**(-5)
    return 30*np.prod(v)**2*t**6*out/16
def run():
    tests=[]
    for w,r in [((.31,.44,.7),.79),((.19,.82,.13),1.21)]:
        v=np.array(w,dtype=T);r=T(r)
        exact=theory(v,r)
        print('expected',exact,flush=True)
        for t in [.04,.02,.01,.005]:
            val=raw5(v,r,T(t))
            err=np.max(abs(val-exact),axis=1)/np.max(abs(exact),axis=1)
            print(t,err,flush=True)
            if t==.01:print(val,flush=True)
            tests.append(dict(v=w,r=float(r),t=t,observed=val.astype(float).tolist(),expected=exact.astype(float).tolist(),relative=err.astype(float).tolist()))
    (root/'results/v19flag.json').write_text(json.dumps(tests,indent=1)+'\n')
if __name__=='__main__':run()
