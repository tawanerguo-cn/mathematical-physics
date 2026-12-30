"""Extra power of Sigma in the non-radial cycle of the energy Euler identity."""
from v20jetdbl_over_cycle import *
from v20cycleeuler import partition,keys
from v20jetpath import search
from v20fraction import FractionChart
def delta(a,b):
    return {k:str(z)for k in sorted(set(a)|set(b))if (z:=sy.expand(sy.sympify(a.get(k,0))-sy.sympify(b.get(k,0))))}
def triple(show=False):
    ctx.cap=16
    G,V=partition(keys[0],4)
    k,L=next((k,V[k])for k in V if len(k[1])==3)
    ref=json.loads((results/'v20cycleeuler_114_4.json').read_text(encoding='utf8'))['rows'][str(k)]['b']
    S=CycleLinear(k[0],())
    E=(Expr(S.expression(L))/S.E).D
    order=(2,6,4,0,7,3,8)
    rays=audit(S.D,E,order)
    assert not any(not n and v<=0 for r,n,v in rays)
    parts=[]
    for p,t in lower(L).items():
        print('tree',p,len(t),flush=True)
        parts.append(record((k[0],p,(15,)),4,t,show))
    W=normalise(action(S.D,vectors(E,9),order,mzv(8),9,show),7)
    parts.append(dict(I=k[0],p=k[1],J=(15,),terms=len(E),order=order,chart='CycleLinear',b={str(i):str(v)for i,v in W.items() if v}))
    T=defaultdict(int)
    for row in parts:
        for m,v in row['b'].items():T[m]+=sy.sympify(v)
    ans={m:str(sy.expand(v))for m,v in T.items()if sy.expand(v)}
    diff=delta(ans,ref)
    print('114 triple',ans,diff,flush=True)
    (results/'v20jetdbl_over_audit114.json').write_text(json.dumps(dict(components=parts,b=ans,difference=diff),indent=1)+'\n',encoding='utf8')
def probe():
    ctx.cap=16
    G,V=partition(keys[0],4)
    for k,L in V.items():
        if len(k[1])==3:continue
        F=FractionChart(*k);D,E=F.lean(F.expression(4,L))
        print(k,len(L),F.paths(D)[:3],flush=True)
        print('alt',search(*k)[:2],flush=True)
if __name__=='__main__':
    import sys
    if 'probe'in sys.argv:probe()
    else:triple('show'in sys.argv)

