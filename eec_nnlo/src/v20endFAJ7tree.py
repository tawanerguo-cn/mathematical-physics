"""One triple plus the total invariant after the J7 projection."""
from v20endFAJ7red import read,results
from v20jthirteen import solve,ctx,Star,FractionChart,raw_ray
from types import FunctionType
from time import perf_counter
import json

def changed(f,**kwargs):
    return FunctionType(f.__code__,dict(f.__globals__,**kwargs),f.__name__,f.__defaults__,f.__closure__)
def raw(key,T):
    from v20rayform import Set
    from v20jetsch import summands
    def cases(col):return {key:T[col]}
    local=changed(summands,cases=cases)
    class Local(Set):
        input=changed(Set.input,summands=local)
    return changed(raw_ray,Set=Local,cases=cases)(key,T)
def run():
    t=perf_counter()
    ctx.cap=max(ctx.cap,14)
    V=[read(c)for c in (0,1,2)]
    keys=[k for k in V[0]if len(k[0])==2 and 15 in k[0]]
    assert all(set(v).issuperset(keys) for v in V)
    out=results/'v20endFAJ7tree.json'
    tab=json.loads(out.read_text(encoding='utf8'))if out.exists()else {}
    for i,k in enumerate(keys):
        # Removed by the exact scaleless subtraction in v20endFAJ7safe.
        if k[0]==(7,15)and 4 in k[1]:continue
        if str(i)in tab:continue
        T={j:v[k] for j,v in enumerate(V)}
        F=FractionChart if 4 in k[1] and len(k[1])>1 else Star
        print('start',i,k,F.__name__,round(perf_counter()-t,1),flush=True)
        if k[0]==(13,15)and k[1]==(1,):z=raw(k,T)
        else:z=solve(k,T,kind=F)
        print('ok',i,round(perf_counter()-t,1),flush=True)
        tab[str(i)]=z
        out.write_text(json.dumps(tab,indent=1)+'\n',encoding='utf8')
    return tab
if __name__=='__main__':run()
