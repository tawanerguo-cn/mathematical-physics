"""Resumable exact pushes of the detector 01 contribution to contraction 1."""
from v20rvjet_d2 import *
from v20rvjet_fastpush import FastEuler
from v20rvjet_taylor import Taylor

def run2(fresh=False):
    G=chain2()
    T=None
    for xp in G:
        fn=results/f'v20rvjet_d2c_{xp.name}.json'
        if not fresh and fn.exists():
            T=load(xp)
        else:
            if T is None:T=pack(weights(),2)
            if xp.name=='Y':op=FastEuler(xp)
            elif xp.name=='X':
                from v20rvjet_d2local import Local
                op=Local(xp)
            else:op=Taylor(xp)
            try:T=op.run(T)
            except ValueError:
                if getattr(op,'miss',None):
                    for (i,k),(p,v0)in op.miss.items():
                        print('uncovered',i,k,len(v0),flush=True)
                raise
            save(xp,T)
            op.partial.cache_clear();op.decompose.cache_clear();op.edge.cache_clear();op.coeff.cache_clear()
        print(xp.name,shape(T),flush=True)
    return G,T
def finish(G,T):
    from v20jpent_finala import final
    from v20jpent_seed import boundary
    R0=final(G,T,boundary(3,G,7) if shape(T)[1]==0 else None)
    g=reg(gamma_key())
    slopes=[(-1)**k+2-2*2**k for k in range(2,8)]
    assert tuple(slopes[:-1])==gamma_key()
    g=list(g)+[s.expand(sum(g[7-k]*(-1)**k*slopes[k-2]*s.zeta(k)for k in range(2,8))/7)]
    V={k:s.expand(sum(g[j]*R0[k-j]for j in range(min(k+7,len(g)))))for k in range(-6,2)}
    print(V,flush=True)
    (results/'v20rvjet_d2.json').write_text(json.dumps(V,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':finish(*run2())

