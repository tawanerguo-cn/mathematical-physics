"""Low-weight projective recurrences, grouped by pole support."""
if __name__=='__main__':
    import v20rfseven_guard as mem
    mem.install(930)
from v20rpair_pole import *
from v20rpair_horner import uniaxis
from v20rvjet_euler import compress
from v20rfseven_guard import usage
from v20rvjet_ibp import addterm
import collections
def angular(n,c,sev,files,limit=55000):
    ts=time.time();W={};coeff={};M={}
    G,I=matrices(sev)
    def flush():
        if not M:return
        T=encoded(M)
        M.clear()
        for e in G[:-1]:
            T=uniaxis(e,T)
        for k,v in T.items():addterm(W,k,v)
        print('proj',n,c,sev,len(T),len(W),usage(),round(time.time()-ts,1),flush=True)
        if len(W)>140000:
            Q0=compress(W)
            W.clear();W.update(Q0)
    for path in files:
        with path.open('rb')as f:
            while chunk:=f.read(codes.size*5000):
                for r in codes.iter_unpack(chunk):
                    if r[10]!=sev:continue
                    mk=r[:11];g=coeff.get(mk)
                    if g is None:g=coeff[mk]=shorten(n,sev,shift(mk))
                    ex=(0,)+r[11:30 if sev else 26]
                    v=Series(list(r[30:35]),prec=NQ)*g
                    addterm(M,ex,v)
                if len(M)>limit:flush()
    flush()
    T=compress(W)
    W.clear()
    print('compact',len(T),usage(),round(time.time()-ts,1),flush=True)
    op=Mixed(G[-1])
    with contextlib.redirect_stdout(None):T=op.run(T)
    print('last',len(T),usage(),round(time.time()-ts,1),flush=True)
    out=I.contract(T)
    val=norm(n,sev,{k-3:v for k,v in out.items()if k>=-3})
    path=results/f'v20rpair_pole{n}_{c}_{sev}.json'

    path.write_text(json.dumps(val,indent=2,default=str)+'\n',encoding='utf8')
    print('value',c,sev,val,flush=True)
    return val
if __name__=='__main__':
    n,c,sev=map(int,sys.argv[1:4])
    angular(n,c,sev,[build/f'v20rpair_p{n}_{c}.bin'])
