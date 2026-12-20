"""Five-dimensional central period after removing apparent poles of the intermediate connection."""
from v20backgap12_compress import *
from v20backgap12_recast import regroup,new
from v20stage import flags,split
import v20backrrone_stage as core
import contextlib
def one(D,C,V,order,N,first=False):
    Z=mzv(N)
    j=order[0]
    L=Stage(D,order)
    idx=Set(D).lookup.get(L.x0)
    omit=idx is None or all(k[idx]>=0 for rows in V.values()for k in rows)
    D,C=L.advance(C,Z,omit)
    V={c:forward(x,L)for c,x in V.items()if x}
    return (D,C,V) if len(order)==1 else dual(D,C,V,first)
def end(D,C,V,order,N,a,c,verbose=False,tilt=None,backend=None,keep=2):
    assert keep==2
    D=D.copy()
    if tilt is None:tilt=((fkey(ring().gens()[0]),1,0),(fkey(ring().gens()[1]),0,1))
    for name,t,u in tilt:D[name]=D[name]+eye(C.nrows())*(t*a+u*c)
    report=verbose or end.once
    D,C,V=one(D,C,V,order[-2:],N,report)
    if report:
        print('penultimate',C.nrows(),[(str(pp(k)),r.rank())for k,r in D.items()],flush=True)
    end.once=False
    if backend:
        from v20backgap12_cross import finish
        return finish(D,C,V,order[-1:],N,report)
    D,C,V=one(D,C,V,order[-1:],N,report)
    return {c:sum(rows.values(),zero(N+1,C.nrows()))*C for c,rows in V.items()}
def chart0(h,A,ids):
    D,T,order=initial(h,A,ids)
    return D,T,order,None
@contextlib.contextmanager
def implementation(order):
    saved=(core.prep,core.apply,core.all_orders)
    core.prep=push_small
    core.apply=end
    end.once=True
    core.all_orders=lambda W,I:[order]
    try:yield
    finally:core.prep,core.apply,core.all_orders=saved

def solve(k,name,start=1,col=-1):
    fam=regroup(new(k))
    fs=next(f for f in fam if tag(f)==name)
    key=(fs[start],*fs[:start],*fs[start+1:])
    rows=[row for row in fam[fs]if col<0 or row[0]==col]
    suffix=''if col<0 else f'_c{col}'
    out=results/f'v20backgap12_final_{k}_{name}{suffix}.json'
    order=(2,3,4,0,1)if name=='A1_C1_C2_C7'else (2,4,3,0,1)
    h,f,A,g=shape(key,rows)
    print('solving',k,name,start,col,len(rows),g.stats(),usage(),flush=True)
    backend=None
    if name=='A1_A7_C2_C4':
        from v20backgap12_cross import CrossBackend
        backend=CrossBackend()
    with implementation(order):
        ans=stage_eval(h,f,A,g,True,chart=chart0,backend=backend)
    if out.exists():assert ans==json.loads(out.read_text(encoding='utf8'))
    else:out.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print('ready',name,k,ans['FAA'],usage(),flush=True)
if __name__=='__main__':
    install(844)
    solve(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:]))
