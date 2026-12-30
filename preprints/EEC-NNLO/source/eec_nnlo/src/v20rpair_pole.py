"""Only the RR m=2 b^-2 and higher poles.  Use three extra b factors for a five-term jet."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
import v20rpair_compact as old
from v20rpair_compact import *
from v20rpair_h import Mobius,Mixed
from v20input import colors
saved=old.prepared
def shorten(n,sev,key):
    return saved(n,sev,key)*Series([0,0,0,1],prec=NQ)
def solve(n,c,sev,T):
    G,I=matrices(sev)
    t0=time.time()
    for xp in G:
        op=Mobius(xp)if xp.name=='h' else Mixed(xp)
        if xp.name=='Y':T=first(op,T)
        else:
            with contextlib.redirect_stdout(None):T=op.run(T)
        print('pass',c,xp.name,shape(T),round(time.time()-t0,1),guard.usage(),flush=True)
        for method in (op.partial,op.decompose,op.edge,op.coeff):method.cache_clear()
    out=I.contract(T)
    val=norm(n,sev,{k-3:v for k,v in out.items()if k>=-3})
    path=results/f'v20rpair_pole{n}_{c}_{int(sev)}.json'
    path.write_text(json.dumps(val,indent=2,default=str)+'\n',encoding='utf8')
    print('finish',n,c,sev,val,round(time.time()-t0,1),flush=True)
    return val
def frombin(n,c,src):
    old.prepared=shorten
    for sev,T in old.blocks(n,c,src):
        solve(n,c,sev,T)
        T.clear()
if __name__=='__main__':
    n,c=map(int,sys.argv[1:3])
    frombin(n,c,[build/f'v20rpair_p{n}_{c}.bin'])
