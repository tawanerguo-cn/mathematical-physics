"""C-weight of the planar five-parton matching coefficient. No fixed-angle root."""
from pathlib import Path
import os,sys,json,time,ctypes as ct,subprocess
from functools import lru_cache
from itertools import permutations
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import numpy as np
from mpmath import mp
from v20pure import mul,cauchy
from v20np5fa_counter import kernels as fixed_kernels
from types import FunctionType
root=Path(__file__).resolve().parents[1]
work=root/'build/v20cmlc'
def load(name):
    return json.loads((root/f'results/{name}.json').read_text(encoding='utf8'))
def save(name,data):
    path=root/f'results/v20cmlc_{name}.json'
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
    tmp.replace(path)
def rule(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return np.ascontiguousarray((np.stack([1+x,w],axis=1))/2)
@lru_cache(None)
def lib(extended=False):
    work.mkdir(parents=True,exist_ok=True)
    dest=work/('long.dll'if extended else 'main.dll')
    src=root/'src/v20cmlc.cpp'
    deps=[src]+[root/f'src/v20np5fa_{p}'for p in ('n4.hpp','spin.hpp','real.cpp')]
    if not dest.exists()or any(d.stat().st_mtime>dest.stat().st_mtime for d in deps):
        args=['g++','-shared','-static-libgcc','-static-libstdc++','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc']
        if extended:args.append('-DLONG')
        subprocess.run([*args,src,'-o',dest],cwd=root,check=True)
    if os.name=='nt':
        import shutil
        with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
            h=ct.CDLL(str(dest))
    else:h=ct.CDLL(str(dest))
    V,I,D=ct.c_void_p,ct.c_int,ct.c_double
    h.cfour.argtypes=[I,V,I,V,I,V,D,I,V];h.cfour.restype=None
    h.ctrace.argtypes=[V,V,V];h.ctrace.restype=None
    h.cbulk.argtypes=[V,I,I,V,V,D,D,D,D,I];h.cbulk.restype=None
    return h
@lru_cache(None)
def hard(n=64):
    q=rule(n).astype(np.longdouble)
    x=q[:,0]**6
    w=q[:,1]*(6/q[:,0])
    a=np.ones((n,n),dtype=np.longdouble)
    b=x[:,None]*a;c=b*x[None,:]
    f=a+b+c
    L=[]
    for A,B,H in permutations((a/f,b/f,c/f)):
        y=6*A*B*H/((A+H)*(B+H)*(A+B))
        amp=w[:,None]*w[None,:]*y*H*(2*H+A*A+B*B)
        L.append((amp,np.log(A),np.log(B),np.log(H)))
    return L
@lru_cache(None)
def tree_values(i=0,j=0,k=0,n=64):
    val=np.zeros(5,dtype=np.longdouble)
    for a,l,r,p in hard(n):
        z=(1+i)*l+(1+j)*r+(k-1)*p
        for t in range(5):
            val[t]+=a.sum()
            a=a*z/(t+1)
    return tuple(map(str,val))
def tree(_,v,i=0,j=0,k=0):
    return mp.polyval(list(map(mp.mpf,tree_values(i,j,k)))[::-1],v)
def extra(b):
    q=lambda i,j:b*(2*mp.beta(1+i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(1+i*b,2+j*b))
    g=lambda i,j:2*b*(mp.beta(i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(2+i*b,2+j*b))
    Q=q(0,2);J=g(2,2)
    L=lambda *v:tree(None,b,*v)
    return [Q,J,2*L(2,-2,2),L(2,2,-2),Q*Q*L(0,0,2),2*Q*J*L(2,0,0),
            (q(2,2)*Q+q(0,4)*J)*L(2,-2,2),g(4,2)*J*L(2,2,-2)]
@lru_cache(None)
def projections():
    g=FunctionType(fixed_kernels.__code__,dict(fixed_kernels.__globals__,tree=tree))
    return cauchy(lambda b:g(None,b)),cauchy(extra)
def calc(G,shape='v20np5fa_shapeneutral_32_2_1e-16'):
    J,F=projections()
    u=np.array(load(shape)['series'])
    s=mul(J[0],G[1:4].sum(0));c4=mul(J[1],G[0])
    terms={'minusS':s,'minusC4':c4,'O_minus_D':J[2],'minusC3':J[3],'disjoint':J[4],'minus2Kq':J[5],'minusKg':J[6]}
    terms['pairQ']=mul(F[0],G[[4,7]].sum(0));terms['pairG']=mul(F[1],G[[5,6]].sum(0))
    terms['triQ']=mul(F[2],u[0]);terms['triG']=mul(F[3],u[1])
    terms['minusXY']=-F[4:].sum(0)
    terms['sum']=sum(terms.values())
    return {k:v.tolist()for k,v in terms.items()}
def predicted():
    J,F=projections()
    L,LA=J[7:9]
    T=L[0];R=(LA[1]/2-L[1]);H=2*R-L[1]
    out=[]
    for a,b,c in ((1,1,1),(2,1,1),(1,1,2),(1,2,1)):
        t=2*(a+c)/(a*b*c)
        out.append([t*T,t*((a+b+c)*R-H)-(1.5/a+1.5/c+11/(3*b))*T])
    return np.array(out)
def four(n,p=0,k=0,mode=0,tiny=1e-25,extended=False):
    p=p or n;k=k or n
    t,w,a=map(rule,(n,p,k))
    v=np.zeros((8,4,5))
    start=time.monotonic()
    lib(extended).cfour(n,t.ctypes.data,p,w.ctypes.data,k,a.ctypes.data,tiny,mode,v.ctypes.data)
    assert np.isfinite(v).all()
    G=v.sum(1);r=calc(G)
    err=G[:4,:2]-predicted()
    print(n,p,k,mode,'seconds',round(time.monotonic()-start,3),'series',np.array(r['sum']),'G poles',err,flush=True)
    out=dict(grid=[n,p,k,mode],tiny=tiny,extended=extended,parts=v.tolist(),series=G.tolist(),poles=err.tolist(),
             projections=projections()[0].tolist(),extra=projections()[1].tolist(),**r)
    save('four_%d_%d_%d_%d_%d'%(n,p,k,mode,int(extended)),out)
    return out
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='tree':
            print(tree_values(),tree_values(n=96),predicted(),projections()[1])
        else:four(*map(int,arg.split(',')))

