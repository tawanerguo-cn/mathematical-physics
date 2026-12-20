"""All-mass PP, PG, GP series with no artificial angular Gram cuts."""
from v20ab_fastmom import *
from v20ab_rrnode import atlas,node
from pathlib import Path
import json,sys,time,os,ctypes as ct
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def bind(quad):
    path=ROOT/'build/v20ab_fastpp'/('q' if quad else 'l')
    path=path.with_suffix('.dll' if os.name=='nt' else '.so')
    if not path.exists() or path.stat().st_mtime<(ROOT/'src/v20ab_fastpp.cpp').stat().st_mtime:
        from v20ab_fastpp_build import build
        build(quad)
    f=(ct.CDLL(str(path),winmode=0) if os.name=='nt' else ct.CDLL(str(path))).batch
    v=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,ct.c_int,ct.c_double,v,v];f.restype=None
    return f

def calc(kind,z,bits,e,U,V,quad=False):
    x,t,h=U;_,s,r=V
    q=1/(1+np.sqrt(1-z));X=x*q;Y=(1-X)/(1-z*X);g=z*X*Y
    u=h*s*(1-g*t)
    data=np.ascontiguousarray(np.stack([x,t,s,h,r],axis=1))
    raw=np.empty((len(x),5))
    bind(quad)({'PP':0,'PG':1,'GP':2}[kind],len(x),z,data,raw)
    assert np.isfinite(raw).all()
    m=np.array(e['M'])[:,1] if bits[1] else np.zeros(3)
    rates=[m]+list(e['chi'].values())
    return u,raw[:,0],np.asarray(rates).T@raw[:,1:].T

def charts():
    for k,t in atlas().items():
        if k not in ['PP','PG','GP']:continue
        for r in t['data']:
            for e in r['charts']:yield k,r['bits'],e

def check(z=.5,quad=False):
    errors=[]
    with ctx.workdps(68):
        for k,b,e in charts():
            eta=np.array([.378,.421,.593])
            a=np.prod(eta[:,None]**np.array(e['M']),axis=0)/[1,2,2]
            J=det(tuple(map(tuple,e['M'])))*np.prod(a)/np.prod(eta)
            u,x,d=calc(k,z,b,e,np.where(b,1-a,a)[:,None],np.where(b,a,1-a)[:,None],quad)
            for shift in [np.array([0,0,0]),np.array([2,-1,3])]:
                h=node(k,z,b,e['M'],eta,list(map(int,shift)))[1]
                q=float((x+shift@d)[0]*J)
                errors.append((abs(q-float(h))/(1+abs(q)),k,b,e['M'],q,float(h)))
    print(max(errors))
    return max(errors)

def result(z,n,quad=False,power=1,scale=1,verbose=False):
    rows=[];t0=time.time()
    for k,b,e in charts():
        a=pack(b,e,n,[scale]*3,[power]*3)
        u,F,L=calc(k,z,b,e,a[0],a[1],quad)
        y=contract(*a[2:],e['mass'],u,F,L,n)
        rows.append(dict(kind=k,bits=b,M=e['M'],series=y.tolist()))
        if verbose:print(k,b,y,flush=True)
    total=np.sum([q['series'] for q in rows],axis=0)
    return dict(z=z,n=n,quad=quad,power=power,scale=scale,coeffs=total.tolist(),charts=rows,seconds=time.time()-t0)
if __name__=='__main__':
    quad='--quad' in sys.argv
    for v in sys.argv[1:]:
        if v=='check':check(.5,quad)
        if v.isnumeric():
            n=int(v);d=result(.5,n,quad,verbose='--verbose' in sys.argv)
            print(n,d['coeffs'],d['seconds'],flush=True)
            (ROOT/f'results/v20ab_fastpp_{n}{"q" if quad else ""}.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf-8')
