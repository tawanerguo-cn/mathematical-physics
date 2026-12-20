"""Exact integer odds transforms, one table per angle and angular term."""
from v20ab_allps import R,g,r,t,l,target,parse,ROOT,prepare
import numpy as np
import os,json,time,sys,ctypes as ct,subprocess
from functools import lru_cache
@lru_cache(None)
def bind():
    root=ROOT/'build';code=ROOT/'src/v20ab_odds.cpp'
    lib=root/('v20ab_odds.dll' if os.name=='nt' else 'v20ab_odds.so')
    if not lib.exists() or lib.stat().st_mtime<code.stat().st_mtime:
        subprocess.run(['g++','-std=gnu++17','-O3','-shared',str(code),'-o',str(lib)]+([] if os.name=='nt' else ['-fPIC']),check=True)
    dll=ct.CDLL(str(lib),winmode=0) if os.name=='nt' else ct.CDLL(str(lib))
    f=dll.odds
    f.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
    f.restype=None
    return f

def lift(f,mask=15,div=1):
    ds=tuple(map(int,f.degrees()))
    dims=np.array(ds,dtype=np.int32)+1
    bound=max(int(c).bit_length() for c in f.coeffs())+sum(q for i,q in enumerate(ds) if mask&(1<<i))+2
    n=(bound+63)//64
    if n>12:
        # Exact large-denominator fallback. The numerical divisions take
        # place only after the integer coefficient collection is complete.
        from v20ab_pstables import odds
        from v20ab_sspoly import mapped
        if mask==15:p,_=odds(f)
        elif mask==14:p=mapped(mapped(mapped(f,1,0),2,0),3,0)
        else:raise ValueError('Unsupported composite mask')
        dst=np.zeros(tuple(dims),dtype=np.float64)
        for v,c in p.terms():dst[v]=int(c)/div
        return dst,ds
    a=np.zeros(tuple(dims),dtype=('V',8*n))
    for v,c in f.terms():a[v]=int(c).to_bytes(8*n,'little',signed=True)
    dst=np.empty(tuple(dims),dtype=np.float64)
    bind()(n,dims.ctypes.data,mask,a.ctypes.data,dst.ctypes.data)
    if div!=1:dst/=float(div)
    return dst,ds
def pull(p,z):
    z=parse(z);P,Q=z.numerator,z.denominator
    n=max(v[1] for v in p)
    rows=[{} for _ in range(n+1)]
    for i,j,k,m,c in p:rows[j][i,i,k,m]=c*Q**(n-j)
    a=P+(Q-P)*g-P*r+P*g*r
    out=0
    for v in reversed(rows):out=out*a+R.from_dict(v)
    return out,Q**n
def table(z,name,obj=None):
    dest=target(z)
    if obj is None:obj=json.loads((dest/(name+'.json')).read_text(encoding='utf-8'))
    f,Q=pull(obj.pop('p'),z)
    original=obj['Q']*Q
    div=original if abs(original).bit_length()>320 else 1
    p,ds=lift(f,div=div)
    obj['Q']=original//div;obj['odds']=ds
    E=np.array(np.nonzero(p),dtype=np.int32)
    coef=p[tuple(E)]
    return dict(**obj,exps=E,coef=coef)
def make(z,force=False,spin6=True):
    t0=time.time()
    dest=target(z)
    meta=dest/'ps.json'
    if not force and meta.exists():return
    if spin6 and (ROOT/'data/v20ab_spin6.json.gz').exists() and (ROOT/'results/v20ab_spin6.json').exists():
        from v20ab_spin6 import stream
        rows=stream(z)
    else:
        prepare(z)
        names=[]
        for k in ['qp','gp']:names+=json.loads((dest/(k+'meta.json')).read_text(encoding='utf-8'))
        rows=((name,None) for name in names)
    dd={};tab={}
    for name,obj in rows:
        data=table(z,name,obj)
        tab[name+'_exps']=data.pop('exps')
        tab[name+'_coef']=data.pop('coef')
        dd[name]=data
    np.savez_compressed(dest/'ps.npz',**tab)
    meta.write_text(json.dumps(dd,separators=(',',':')),encoding='utf-8')
    print(z,'odds',len(dd),round(time.time()-t0,2),flush=True)
@lru_cache(1)
def tables(z):
    make(z)
    dest=target(z)
    out=json.loads((dest/'ps.json').read_text(encoding='utf-8'))
    with np.load(dest/'ps.npz') as a:
        for name,d in out.items():d.update(exps=a[name+'_exps'],coef=a[name+'_coef'])
    return out
def check():
    from v20ab_pstables import odds
    f=2**152*(g-t*l)*(2+g*r)**5*(5-r+l)**3+(2*g*t*l-4)**7
    out,ds=lift(f)
    z,w=odds(f)
    tmp=np.zeros_like(out)
    for v,c in z.terms():tmp[v]=float(c)
    assert tuple(w)==ds and np.array_equal(tmp,out)
    print('exact table check',ds)
if __name__=='__main__':
    for z in sys.argv[1:]:
        if z=='check':check()
        else:make(z)
