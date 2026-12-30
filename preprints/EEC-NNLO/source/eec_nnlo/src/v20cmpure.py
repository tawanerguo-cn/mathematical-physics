"""C moment of the regulated five-particle q qbar + 3g cut in FFF."""
from pathlib import Path
import json,os,subprocess,ctypes as ct,time
from functools import lru_cache
from hashlib import sha256
from v20pure_grid import gauss,rad,ang,np,ROOT
DIR=ROOT/'build/v20cmpure'
RES=ROOT/'results'
@lru_cache(None)
def lib():
    DIR.mkdir(exist_ok=True,parents=True)
    h=[ROOT/'src'/f for f in ('v20cmpure.cpp','v20purespin.hpp','v20purespin_reference.hpp')]
    stamp=sha256(b''.join(f.read_bytes()for f in h)).hexdigest()[:12]
    dll=DIR/(stamp+('.dll'if os.name=='nt'else'.so'))
    if not dll.exists():
        subprocess.run(['g++','-O3','-std=c++17','-march=native','-fno-math-errno','-fno-trapping-math',
            '-shared',str(h[0]),'-o',str(dll)]+(['-static-libgcc','-static-libstdc++']if os.name=='nt'else['-fPIC']),check=True,cwd=DIR)
    t=ct.CDLL(str(dll))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    t.tensor.argtypes=[ct.c_int]*8+[dp]*5
    t.local.argtypes=[ct.c_int,dp,dp]
    t.tensor.restype=t.local.restype=None
    return t
def local(x):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,8)
    w=np.zeros((len(x),6))
    lib().local(len(x),x,w)
    return w
def power(n,p):
    x,w=gauss(n)
    return x**p,w*p*x**(p-1)
def uv(n,p=2,duffy=True):
    x,h=power(n,p)
    s,t=np.meshgrid(x,x)
    w=h[:,None]*h
    if duffy:
        # s=U+V or A+B, t=U/V or B/A. Use the row-interchange symmetry.
        u=s*t/(1+t);v=s/(1+t)
        U=np.r_[u,1-v];V=np.r_[v,1-u]
        A=np.r_[1-u,v];B=np.r_[1-v,u]
        w=2*np.r_[w*s/(1+t)**2,w*s/(1+t)**2]/(U*V)
    else:
        U=s;V=t;A=1-s;B=1-t
        w=w/(U*V)
    return np.ascontiguousarray(np.stack([U,V,A,B,w],axis=-1).reshape(-1,5))
def phi(n,p=1):
    x,w=power(n,p)
    return np.ascontiguousarray(np.column_stack([np.cos(x*np.pi),np.sin(x*np.pi),np.ones(n),np.zeros(n),w]))
def save(name,w):
    p=RES/('v20cmpure'+('_'+name if name else '')+'.json')
    f=p.with_suffix('.part')
    f.write_text(json.dumps(w,ensure_ascii=False,indent=1,allow_nan=False)+'\n',encoding='utf8')
    f.replace(p)
def lattice(m):
    x=(np.arange(m)+1/3)*2*np.pi/m
    a,b=np.meshgrid(x,-x)
    return (np.ascontiguousarray(np.column_stack([np.cos(x),np.sin(x),np.ones(m),np.zeros(m),np.full(m,1/m)])),
        np.ascontiguousarray(np.stack([np.cos(a),np.sin(a),np.cos(b),np.sin(b),np.full_like(a,1/m**2)],axis=-1).reshape(-1,5)))
def calc(n,m,h,mask=-1,last=4,p=2,scale=0,tiny=1.e-28,duffy=True,flag=0,charts=range(6)):
    beg=time.monotonic()
    g=uv(h,p,duffy)
    e,a=lattice(m)
    if mask>0:e=phi(m,2)
    R=np.concatenate([rad(n,t,scale,2.,tiny)for t in (2,1)])
    out={}
    for i in charts:
        v=np.zeros(5)
        lib().tensor(i,mask,flag,last,n+1,len(a),len(e),len(g),R,e,a,g,v)
        assert np.isfinite(v).all()
        out[str(i)]=v.tolist()
    return dict(conf=[n,m,h,mask,last,p,scale,tiny,duffy,flag],parts=out,
                total=np.sum(list(out.values()),axis=0).tolist(),seconds=time.monotonic()-beg)
def run(n,m,h,mode='all',**kw):
    if mode=='edge':
        y=[calc(n,m,h,mask=1<<i,**kw) for i in range(4)]
        return dict(cells=y,total=np.sum([v['total']for v in y],0).tolist(),
                    seconds=sum(r['seconds']for r in y))
    return calc(n,m,h,mask=0 if mode=='in'else -1,**kw)
if __name__=='__main__':
    from v20rfseven_guard import install
    import sys
    install(930)
    for s in sys.argv[1:]:
        mode,*q=s.split(',')
        r=run(*map(int,q[:3]),mode,p=float(q[3])if len(q)>3 else 2,last=int(q[4])if len(q)>4 else 4)
        print(s,r['total'],round(r['seconds'],2),flush=True)
        save(s.replace(',','_'),r)

