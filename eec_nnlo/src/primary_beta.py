"""Nine smooth probes directly comparable with nsref. No angle interpolation."""
import json
import numpy as np
from primary_local import local
from primary_fixed_mc import stats,net,ROOT
from primary_h import smooth
from primary_ss import integrand
from abrr_tree import dot
from multiprocessing import Pool
from scipy.special import roots_legendre
import math,time,sys
def basis(z):
    a=[np.ones_like(z),z];b=[a[0],1-z]
    for j in range(2,9):
        a.append(z*a[-1]);b.append(b[1]*b[-1])
    return np.stack([9*math.comb(8,j)*a[j]*b[8-j] for j in range(9)],axis=-1)
def pair(p,q):
    d=dot(p,q)
    z=d/(2*p[:,0]*q[:,0])
    return (6*d*(1-z))[:,None]*basis(z)
def measure(p):
    return sum(pair(p[:,i],p[:,j]) for i in range(len(p[0])) for j in range(i))
def cross(p,K,a):
    W=measure(p)
    R=0
    for i in range(p.shape[1]):
        f=p[:,i]
        h=pair(f,K)
        W+=h
        R=R+pair(f,a)+pair(f,K-a)-h
    return W,R
def real(v):
    q=v[:,7]**2
    zero=local(v,0.,cross,measure)
    finite=local(v,q,cross,measure)
    return np.column_stack([zero,(2/3)*((finite-zero)*(2/v[:,7,None])+2*np.log(v[:,0,None])*zero)])
def work(i):
    def hp(v):
        z=v[:,4]
        t=(smooth(v,z,True,1+i%2)+smooth(v,z,False,1+i%2))[:,:2]
        return (6*z*(1-z)*(1.5*t[:,0]+t[:,1]))[:,None]*basis(z)
    def ss(v):
        z=v[:,-1]
        a=integrand(v,z,False)+integrand(v,z,True).sum(1)
        return (6*z*(1-z)*a)[:,None]*basis(z)
    vh=net(hp,5,13,173332+i)+net(ss,8,14,173432+i)
    r=net(real,8,17,173532+i)
    return np.r_[r,vh]
def sample():
    start=time.perf_counter()
    with Pool(6) as p:
        r=[]
        for x in p.imap(work,range(24)):
            r.append(x)
            if len(r)%6:continue
            a=stats(r)
            print(len(r),a['mean'][9:18],a['se'][9:18],time.perf_counter()-start,flush=True)
            (ROOT/'results/primary_beta_mc.json').write_text(json.dumps(a,allow_nan=False)+'\n')
def node(z):
    from amplitude_qqg import stripped
    from ab_secondary import components
    import nlo
    from mpmath import mp
    mp.dps=34
    a=str(z)
    cat=-8*(stripped(a,channel='E20',nmax=84)+stripped(a,channel='E11',nmax=84))
    return [float(cat),float(components(a,16)['subtotal']),float(nlo.components(a)[0]+2*nlo.identical(a))]
def extras(arg):
    import exch,subprocess
    from abrr_virt_check import transition
    n,k=arg
    t,w=roots_legendre(n);t=(1+t)/2;w=w/2
    lines=subprocess.check_output([str(exch.BIN),str(k),'5'],input=''.join(f'{a:.18g}\n' for a in t),text=True)
    X=np.array([float(r.split()[3]) for r in lines.splitlines()])
    C=(w*6*t*(1-t)*X)@basis(t)
    t,w=roots_legendre(3*n);t=(1+t)/2;w=w/2
    x=t*t*(3-2*t);w=w*6*t*(1-t)
    Y,V=np.meshgrid(x,x);Z=(1-Y)*V;S=(1-Y)*(1-V)
    T=Y/Z+Z/Y+2*S/(Y*Z)
    a=np.log(S);l=np.log(Y*Z)
    W=(1-Y)*np.outer(w,w)*T
    fs=a*np.pi**2/6+146*a/27+8*l/3-7*np.pi**2/18+37*1.2020569031595943/9-5867/324
    H=transition(S,Y,Z)
    def ang(x,y,z):
        q=x/((x+y)*(x+z))
        return (3*x*(1-q))[:,:,None]*basis(q)
    B=ang(Y,Z,S)+ang(Z,Y,S)+ang(S,Y,Z)
    E=np.einsum('ij,ijk->k',W*(fs-H*l/3),B)
    F=np.einsum('ij,ijk->k',W*(H+1.5),B)
    return np.vstack([C,E,F])
def inputs():
    import exch
    exch.build()
    out=[]
    with Pool(5) as p:
        for n,k in ((48,18),(92,24)):
            ext=p.apply_async(extras,((n,k),))
            t,w=roots_legendre(n);t=(1+t)/2;w=w/2
            G=np.array(p.map(node,t,chunksize=2))
            A,B,D=(G.T*(w*6*t*(1-t)))@basis(t)
            X,E,F=ext.get()
            a=dict(n=n,k=k,D3=A+E,V=B,F0=2*(D-F),X=X)
            out.append({key:(v.tolist() if isinstance(v,np.ndarray) else v) for key,v in a.items()})
            print(n,'D3',a['D3'],flush=True)
            (ROOT/'results/primary_beta_GL.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    if '--inputs' in sys.argv:inputs()
    else:sample()
