"""Direct 4D integration of regulated qqgg using complex helicity amplitudes. J=L=1."""
from importlib.util import spec_from_file_location,module_from_spec
from phase_mom3 import ROOT
import numpy as np
import json,sys,time
from scipy.special import roots_legendre
from itertools import combinations
from singlet_rv import angles
spec=spec_from_file_location('_quadbox',ROOT/'src/singlet_box.py')
box=module_from_spec(spec);spec.loader.exec_module(box)
def batch(p):
    k=object.__new__(box.K)
    k.a,k.b,k.s=({(i+1,j+1):m[i,j] for i in range(6) for j in range(6)} for m in angles(p))
    v,a,b,c,d,e=(k.s[i,j] for i,j in combinations(range(1,5),2))
    r=v+a+c;u=v+b+d
    def ratio(x):
        ans=np.zeros_like(v)
        left=np.ones_like(x,dtype=bool)
        for tt,bb in ((r,v),(u,v),(r,1.),(u,1.),(r,u),(u,r),(r,e),(u,e),(v,e),(e,v),(1.,e),(e,1.)):
            ok=np.isclose(x,tt/bb,rtol=1e-10,atol=1e-15)&left
            ans=np.where(ok,bb,ans)
            left&=~ok
        if np.any(left):raise ValueError(str(x[left][:3]))
        return ans
    class G:
        @staticmethod
        def log(x):return (x-1)*ratio(x)
    box.mp=G
    box.L0=lambda x:-ratio(x)
    box.L1=lambda x:-ratio(x)/2
    box.easy=lambda s,t,v,w:-(s-v)-(t-v)-(s-w)-(t-w)+(s*t-v*w)-(s-t)**2/2
    box.triangle=lambda *args:-1.5
    box.hard=lambda s,t,v,w,I:-(t-v)-(t-w)-(s-t)**2/2+(s-v)*(s-w)/2+((s-v-w)/2+v*w)*I
    t=0.
    for h in ('++','--','+-','-+'):
        t=t+(box.tree(k,h).conj()*box.F(k,h)).real
    H=r*u-v
    D=(1-v-e)**2-4*v*e
    damp=v*a*b*c*d*e**4*(a+b+e)*(c+d+e)*r*u*H**4*D**2
    return (t*damp).reshape(-1,6).sum(axis=1)/16
def direct(z,n,m):
    t,w=roots_legendre(n);t=(1+t)/2;w=w/2
    a,h=roots_legendre(m)
    b=np.arange(2*m+1)*2*np.pi/(2*m+1)+.01303
    i,j,k,l=np.indices((n,n,m,len(b))).reshape(4,-1)
    x=t[i];jac=(1-x)/(1-z*x);y=t[j]*jac
    g=w[i]*w[j]*h[k]/(2*len(b))*jac*(x*y)**2/2
    ny=a[k];r=np.sqrt(1-ny**2)
    sphere=np.stack([r*np.cos(b[l]),ny,r*np.sin(b[l])],axis=1)
    p=x[:,None]*np.array([1,0,0,1])/2
    q=y[:,None]*np.array([1,2*np.sqrt(z*(1-z)),0,1-2*z])/2
    N=np.array([1,0,0,0])-p-q
    M=np.sqrt((1-x)*(1-t[j]))
    dot=(N[:,1:]*sphere).sum(axis=1)
    R=np.column_stack([N[:,0]+dot,M[:,None]*sphere+N[:,1:]*(1+dot/(N[:,0]+M))[:,None]])/2
    e=np.stack([p,q,R,N-R],axis=1)
    out=[]
    for key,order,weight in [('qq',(0,1,2,3),1),('qg',(0,2,1,3),4),('gg',(2,3,0,1),1)]:
        v=0.
        for j in range(0,len(g),4096):
            v+=np.sum(g[j:j+4096]*batch(e[j:j+4096,order]))*weight
        out.append((key,float(v)))
        print(n,m,key,v,flush=True)
    return dict(out)
if __name__=='__main__':
    t=time.time()
    data=json.loads((ROOT/'results/sbox3_11.json').read_text())['point']['0.5']
    out=[]
    for n,m in [(11,10),(22,15)]:
        a=direct(.5,n,m)
        r={k:abs(x/float(data[k])-1) for k,x in a.items()}
        print(r,time.time()-t,flush=True)
        out.append(dict(n=n,m=m,nphi=2*m+1,value=a,relative=r))
    (ROOT/'results/sbox3_quad.json').write_text(json.dumps(dict(z=.5,analytic=data,direct=out),indent=2)+'\n')
    assert max(r.values())<1e-6
