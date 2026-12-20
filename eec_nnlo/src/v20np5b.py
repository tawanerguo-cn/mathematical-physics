"""Non-flavour scalar double differences. Single thread per loaded library."""
from v20np5 import np,ct,os,root,subprocess,lru_cache
from itertools import combinations,permutations
folder=root/'build/v20np5b'
def library(color):
    if color not in (0,1,2):raise ValueError('non-flavour colour')
    return folder/(['v20np5b_fff','v20np5b_ffa','v20np5b'][color]+('.dll' if os.name=='nt' else '.so'))
pairs=list(combinations(range(5),2))
def build(color=2):
    lib=library(color)
    folder.mkdir(exist_ok=True,parents=True)
    if not (root/'build/v20np5/bulkq.h').exists():
        raise FileNotFoundError('Prepare original tables with python src/v20np5_bulk.py first')
    if color!=2:
        h=(root/'src/v20angpair.hpp').read_text(encoding='utf-8-sig').split('inline T Cweight')[0]+'}\n'
        h=h.replace('namespace v20ap {','namespace b5ap {')
        h=h.replace('#include "v4b_poly.hpp"','using v20ap::gg;')
        h=h.replace('#include "v20angpair_k.hpp"','using v20ap::tree3; using v20ap::tree4;')
        h=h[:h.index('T r[10],mx=0;')]+'T rho=1;\n    '+h[h.index('T energy=sq('):]
        (folder/'v20np5b_pair.hpp').write_text(h,encoding='utf8')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
        '-fno-trapping-math','-shared','-static' if os.name=='nt' else '-fPIC',
        f'-DNP5_COLOR={color}','-Ibuild/v20ang','-Ibuild/v20np5','-Ibuild/v20np5b','-Isrc','src/v20np5b.cpp','-lquadmath','-o',str(lib)],
        cwd=root,check=True)
@lru_cache(None)
def kernel(color=2):
    lib=library(color)
    if not lib.exists():build(color)
    k=ct.CDLL(str(lib));k.np5b.restype=k.np5b_compare.restype=None
    return k

def point(x,z=.5,full=False,spin=2,tol=.001,mode=0,power=.65,color=2):
    """Per row: chart,i,j,E[0:5],t,u,theta,phi,w,cutT,cutU,abs jac.
    Returns four terms (3 components each), the double difference, estimated
    dot-product error after and before recovery, counts for both recoveries,
    then old and current average transport logs times each single face.
    The Jacobian in x is used in the precision decision only."""
    x=np.ascontiguousarray(np.atleast_2d(x),float)
    if (x.shape[1]!=16 or spin not in (1,2,3,4) or mode not in range(5) or
            full not in (False,True,2) or not (0<z<1 and tol>0)):raise ValueError('domain')
    if not (np.isfinite(x).all() and np.all((x[:,:3]>=0)&(x[:,:3]<[3,5,5])&(x[:,:3]==x[:,:3].astype(int)))
            and np.all(x[:,1]!=x[:,2]) and np.all(x[:,8:10]>0) and np.all(x[:,12:]>0)
            and np.all(x[:,12]<1)):raise ValueError('domain')
    if mode:
        idx=x[:,1:3].astype(int)
        is_pivot=x[:,3:8]<0
        others=(~is_pivot).copy();others[np.arange(len(x))[:,None],idx]=False
        if (np.any(is_pivot.sum(1)!=1) or np.any(others.sum(1)!=2)
            or np.any((x[:,3:8][others]<=0)|(x[:,3:8][others]>=1))):raise ValueError('pivot')
        if mode>=3 and (np.any(idx>=3) or np.any(is_pivot[:,3:])):raise ValueError('reference')
    elif np.any(x[:,3:8]<=0):raise ValueError('energy')
    out=np.empty((len(x),21))
    kernel(color).np5b(len(x),ct.c_double(z),ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data),
                  int(full),spin,ct.c_double(tol),int(mode),ct.c_double(power))
    if not np.isfinite(out[:,:14]).all():raise ArithmeticError('nonfinite')
    return out

def compare(x,mode=3,ext=3,color=2):
    x=np.ascontiguousarray(np.atleast_2d(x),float)
    if x.shape[1]!=13 or ext not in (3,4) or mode not in (3,4):raise ValueError('comparison')
    if (not np.all(np.isfinite(x)) or np.any(x[:,4:9]<=0) or np.any(x[:,9:11]<0)
        or np.any((x[:,:3]<0)|(x[:,:3]>2)|(x[:,:3]!=np.trunc(x[:,:3])))
        or np.any(x[:,1]==x[:,2]) or not np.all(np.isin(x[:,3],[7,15,23,31]))):raise ValueError('domain')
    out=np.empty((len(x),8))
    kernel(color).np5b_compare(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data),mode,ext)
    return out

sectors=np.array([[k,j,i,*order] for k in range(3) for i,j in pairs
                    for order in permutations(sorted(set(range(5))-{i,j}))])
def direct(nodes,powers=(1.2,1.2,1.6,1.6,1.),cut=1,orientation=0):
    """One equally likely sorted spectator sector per point."""
    u=np.asarray(nodes,float)
    n=len(u)
    g=sectors[(u[:,0]*len(sectors)).astype(int)]
    w=u[:,1:6];h=w**np.array(powers);a=h[:,4];b=(1-w[:,4])**powers[-1]
    jac=len(sectors)*np.prod(np.array(powers[:4])/w[:,:4],axis=1)*powers[-1]*a*b/((a+b)**2*w[:,4]*(1-w[:,4]))
    e=np.ones((n,5));e[np.arange(n),g[:,4]]=h[:,0];e[np.arange(n),g[:,5]]=h[:,0]*h[:,1]
    return np.c_[g[:,0],g[:,[2,1] if orientation else [1,2]],e,2*h[:,2:4],2*np.pi*u[:,6:8],a/(a+b),np.full((n,2),cut),jac]
charts=sectors[::2]
fresh=charts[(charts[:,1:4]<3).all(1)]
def warp(t,p):
    a=t**p;b=(1-t)**p;v=a/(a+b)
    return v,p*b/((a+b)*t*(1-t))

def radii(w,a,powers,profile):
    p=np.array(powers[2:4])
    if not profile:return 2*w**p,w/p
    s=(a*(1-a))[:,None]**profile
    L=np.log1p(1/s)
    return 2*(s*np.expm1(w*L))**p,-np.expm1(-w*L)/(L*p)

def pivot(nodes,powers=(1.25,1.35,1.8,1.8,1.8),cut=1,orientation=0,options=charts,spread=0.,profile=0.):
    u=np.asarray(nodes,float)
    if u.ndim!=2 or u.shape[1]!=8 or not np.all((u>0)&(u<1)):raise ValueError('open cube')
    if not (orientation in [0,1] and len(powers)==5 and min(powers)>0 and spread>=0 and profile>=0):raise ValueError('map')
    n=len(u);w=u[:,1:6]
    g=options[(u[:,0]*len(options)).astype(int)]
    v,J=warp(w[:,:2],np.array(powers[:2]))
    a,da=warp(w[:,4],powers[-1])
    t,inv=radii(w[:,2:4],a,powers,profile)
    if spread:
        L=-spread*np.log(a*(1-a))[:,None]
        # For x=v/(1-v), log((s+x)/(1+x)) is uniform on [log s,0].
        J*=v*L/(-np.expm1(-v*L))
        v=np.expm1(L*v)/np.expm1(L)
    jac=len(options)*np.prod(J/inv,axis=1)*a*da
    e=np.ones((n,5));e[np.arange(n),g[:,3]]=-1
    e[np.arange(n),g[:,4]]=v[:,0];e[np.arange(n),g[:,5]]=v[:,1]
    return np.c_[g[:,0],g[:,[2,1] if orientation else [1,2]],e,t,2*np.pi*u[:,6:8],a,np.full((n,2),cut),jac]

def integrand(z,nodes,orientation=0,mode=3,spin=3,tol=.05,
              powers=(1.45,1.45,1.3,1.3,1.8),spread=1.2,profile=.7,color=2):
    """All-angle raw B at any 0<z<1. First coordinate selects one of
    nine charts. No pole references are needed. Second return value is a
    contraction-only error estimate, excluding geometry and integration."""
    if mode not in (3,4) or spin not in (2,3,4):raise ValueError('transport')
    nodes=np.asarray(nodes,float)
    x=pivot(nodes,powers,orientation=orientation,options=fresh,spread=spread,profile=profile)
    y=point(x,z=z,full=True,spin=spin,tol=tol,mode=mode,power=0,color=color)
    dt,du=radii(nodes[:,3:5],x[:,12],powers,profile)[1].T
    f=y[:,12]+(y[:,17]-y[:,18])*du+(y[:,19]-y[:,20])*dt
    return x[:,-1]*f,x[:,-1]*y[:,13]
if __name__=='__main__':build()
