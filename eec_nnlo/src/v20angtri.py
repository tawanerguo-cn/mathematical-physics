from v20angtri_build import root,lib,build,names
import numpy as np
from scipy.special import roots_legendre
from functools import lru_cache
import ctypes as ct
import sympy as sp,json
@lru_cache(None)
def kernel():
    if not lib.exists():build()
    return ct.CDLL(str(lib))
def evaluate(j,r,s,v,cs,select=7):
    c=np.ascontiguousarray(cs,float)
    out=np.empty((len(c),6,2))
    kernel().evaluate(ct.c_int(j),ct.c_double(r),ct.c_double(s),ct.c_double(v),ct.c_int(len(c)),ct.c_void_p(c.ctypes.data),ct.c_void_p(out.ctypes.data),ct.c_int(select))
    return out
def exact():
    dat=json.loads((root/'results/v19jets.json').read_text(encoding='utf8'))['jets']
    def at(x):
        return float(sp.sympify(x,locals={'Z2':sp.zeta(2),'Z3':sp.zeta(3)}))
    return np.array([[at(dat[k][l][i])for l in (0,1)] for k,i in [('q',0),('q',1),('q',3),('g',2),('g',3),('g',4)]])
@lru_cache(None)
def rule(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2
def energies(n):
    x,w=rule(n)
    cut=1/np.sqrt(2)
    A=np.r_[cut*x**2,cut+(1-cut)*x,1+(np.sqrt(2)-1)*x]
    W=np.r_[2*w/x,(1-cut)*w/(cut+(1-cut)*x),(np.sqrt(2)-1)*w/(1+(np.sqrt(2)-1)*x)]
    for a,h in zip(A,W):
        p=min(1,max(1,1/a)*cut)
        for y,k in zip(np.r_[p*x**2,p+(1-p)*x],np.r_[2*w/x,w*(1-p)/(p+(1-p)*x)]):
            if not k:continue
            yield a,a*y,h*k
            yield a*y,a,h*k
def axis(j,r,s):
    p=evaluate(j,r,s,1.e-10,[-1,0,1])
    a=(p[0]+p[2])/2;b=p[1]
    val=(a+b)/2
    val[:,1]-=(a[:,0]-b[:,0])/2
    return val
def flag(n):
    v=np.zeros((2,6,2))
    for r,s,h in energies(n):
        for j in [0,1]:v[j]+=h*axis(j,r,s)/2
    return v
def vrule(kind,n,k):
    # Split at every change in the angular gate. v=sqrt(u).
    roots=([0.,2/3,1/np.sqrt(2),1/(1+1/np.sqrt(8)),1.,np.sqrt(2)] if not kind
       else [0.,1/(1+np.sqrt(8)),1/3,1/np.sqrt(8),.5])
    x,w=rule(n)
    for a,b in zip(roots,roots[1:]):
        for v,g in zip(a+(b-a)*x,w*(b-a)):
            def c0(q):return ((8/q-1)*v*v-1)/(2*v) if kind else (1+v*v-q*min(1,v*v)/8)/(2*v)
            walls=[c0(1),c0(2)]
            if kind:walls.append(-v/2)
            theta=[0]+sorted(np.arccos(t) for t in walls if -1<t<1)+[np.pi]
            phi=[];wt=[]
            y,z=rule(k)
            # Asymptotically smooth the two logarithmic endpoints.
            h=np.sin(np.pi*y/2)**2
            dz=np.sin(np.pi*y)*z/2
            for t0,t1 in zip(theta,theta[1:]):
                phi.extend(t0+(t1-t0)*h)
                wt.extend((t1-t0)*dz)
            f=np.asarray(phi);p=np.asarray(wt)
            # Analytically subtract the spin-correlated polynomial at v=0 before integrating the angle.
            yield v,2*g/v,np.cos(f),p,2*np.log(2*np.sin(f))
def triangle(n,m,k):
    f=np.zeros((2,6,2));fl=f.copy()
    nodes=[list(vrule(j,m,k))for j in (0,1)]
    for r,s,h in energies(n):
        for j in (0,1):
            x=evaluate(j,r,s,1.e-10,[-1,0,1])
            a=(x[0]+x[2])/2;B=x[1]
            init=(a+B)/2
            init[:,1]-=(a[:,0]-B[:,0])/2
            fl[j]+=h*init/2
            for v,g,c,w,log in nodes[j]:
                row=evaluate(j,r,s,v,c)
                if v<1:row-=B[None,:,:]+(a-B)[None,:,:]*c[:,None,None]**2
                row[:,:,1]+=row[:,:,0]*(2*np.log(v)+log[:,None])
                f[j]+=h*g/2*np.einsum('i,ijk->jk',w,row)
    # C has no physical integrand for v>1/2. Its endpoint subtraction still runs to u=1.
    L=np.log(4.)
    f[1]-=L*fl[1]
    f[1,:,1]+=L**2*fl[1,:,0]/2
    return fl,f
if __name__=='__main__':
    from time import perf_counter
    result=dict(scope='Reference hard triangle, t=0 single-angle face. Parent universal constants. Not the total R*.',names=names,orders=[])
    for p in [(6,6,12),(9,8,16),(12,10,20)]:
        t=perf_counter();fl,f=triangle(*p)
        dev=abs(fl.sum(0)-exact())
        print(p,round(perf_counter()-t,2),'flag max abs',dev.max(),f.sum(0),flush=True)
        result['orders'].append(dict(order=p,flag=fl.tolist(),flag_abs=dev.tolist(),values=f.tolist(),sum=f.sum(0).tolist()))
        (root/'results/v20angtri.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
