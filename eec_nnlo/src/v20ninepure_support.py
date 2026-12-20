"""Resolve moving support in the inner azimuth before interpolating radial variables."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure import ROOT,WORK,DST,stage,get,name,np,subprocess,lru_cache,grid,sys,time
import v20pure_faces as sf
from ctypes import CDLL,c_int,c_double
from math import factorial
@lru_cache(None)
def lib():
    WORK.mkdir(exist_ok=True,parents=True)
    dll=WORK/'support.dll'
    sources=[ROOT/'src'/s for s in ('v20ninepure_support.cpp','v20pure.cpp','v20purespin.hpp')]
    if not dll.exists()or dll.stat().st_mtime<max(p.stat().st_mtime for p in sources):
        subprocess.run(['g++','-std=c++17','-march=native','-O3','-fno-math-errno',
            '-fno-trapping-math','-DFAST','-shared',str(sources[0]),'-o',str(dll)],check=True,cwd=WORK)
    f=CDLL(str(dll),winmode=0)
    v=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    i=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    f.support.argtypes=[c_double,c_int,i,v,c_int,v,c_int,v,c_int,c_int,v]
    f.support.restype=None
    return f
@lru_cache(None)
def angles(m):
    x,w=grid.gauss(m)
    y=np.pi*(np.arange(m)+.5)/m
    return np.ascontiguousarray(np.column_stack([x,w,np.cos(y),np.sin(y),np.cos(y),np.sin(y)]))
def cell(z,i,rad,ang,p,j,method):
    n=np.array(list(map(len,rad)),np.int32);r=np.concatenate(rad);v=np.zeros(5)
    lib().support(z,i,n,r,len(p),p,len(ang),ang,j,method,v)
    assert np.isfinite(v).all(),(z,i,n,v)
    return v
def rule(n,g,tiny,scale,warp):
    a=grid.rad(n,g,scale,2,tiny).copy()
    if warp!=1:
        # r = c*s/(1-s+c*s), J = d log r / d log s
        x=a[:,0].copy();x[0]=0
        den=1+(warp-1)*x
        W=a[:,1:].copy();L=g*np.log(warp/den)
        for k in range(5):
            a[:,k+1]=sum(W[:,k-j]*L**j/factorial(j)for j in range(k+1))/den
        a[1:,0]=x[1:]*warp/den[1:]
    return a
def evaluate(z,i,n,m,h,kind,method=2,scale=0,warp=(1,1,1,1),tiny=1e-24):
    rr=[rule(n,g,tiny,scale,c)for g,c in zip((2,1,2,1),warp)]
    pg=i>=6
    root=6<=i<10
    p=grid.splitp(h,pg,-1 if scale==-1 else 0)
    if root:
        rr[2]=grid.ordinary(n,2)
        rr[2][:,0]=1-rr[2][:,0]
    index=i+6 if root else i
    if kind=='in':
        for r in rr:r[:,1]=0
        if method:y=cell(z,index,rr,angles(m),p,0,method)
        else:y=grid.block(z,index,rr,grid.ang(m),p)
        assert np.max(abs(y[:-1]))==0
        return y[-1]
    terms=[]
    for k in (0,2,1,3):
        if root and k==2:continue
        ang=sf.reduced_angles(i,k,m,False)
        j=1 if ang[0,1]!=0 else 2
        e=rr[k][:1].copy();e[:,2:]=0
        use=[e if l==k else s for l,s in enumerate(rr)]
        if method:y=cell(z,index,use,angles(m),p,j,method)
        else:y=grid.block(z,index,use,ang,p)
        terms.append(y.tolist())
        rr[k][0,1]=0
    return terms
def recalc(z,n,m,h,kind,method=2,scale=0,rows=tuple(range(12)),warp=(1,1,1,1)):
    assert kind in ('in','face')
    ids='all'if tuple(rows)==tuple(range(12))else '-'.join(map(str,rows))
    ptag='_'+'-'.join(map(str,warp))if tuple(warp)!=(1,1,1,1)else''
    def calc():
        out={}
        for i in rows:
            t=time.perf_counter()
            q=evaluate(z,i,n,m,h,kind,method,scale,warp)
            out[str(i)]=q
            print(z,i,kind,method,round(time.perf_counter()-t,1),np.sum(q,0),flush=True)
        return dict(kind=kind,orders=[n,m,h],method=method,scale=scale,warp=warp,rows=out)
    return stage(z,f'cap{kind}_{n}_{m}_{h}_{method}_{scale}_{ids}'+ptag,calc)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        key,z,n,m,h,t,scale,ids,*args=arg.split(',')
        r=range(12)if ids=='all'else tuple(map(int,ids.split('-')))
        recalc(float(z),int(n),int(m),int(h),key,int(t),int(scale),r,*[tuple(map(float,p.split('-')))for p in args])
