"""Final a axis, normalization and exact check of detector 12."""
from v20jric_restore import *
from v20jric_seed import initialX
from v20jpent_finala import final
import sympy as s
import v20rvjet_rat as rat
def main():
    G,Y,T=generate()
    print('terminal residues',[(str(P[i]),M.rank())for i,M in G[-1].next.items()],flush=True)
    val=shape(T)[1]
    if val==0:
        from v20jric_lastseven import extend
        extend()
        G,Y=initialX()
        import v20jpent_te0
        from v20jric_te7 import terminal0
        v20jpent_te0.terminal0=terminal0
    assert len(Y)>=8-val
    Z=final(G,T,Y)
    R=rat.reg(gamma_key())
    D={k:s.expand(sum(R[i]*Z[k-i]for i in range(min(len(R),k+7))))for k in range(-6,2)}
    print('result',[str(x.evalf(8))[:130]for x in D.values()],flush=True)
    syms=sorted(set().union(*(v.free_symbols for v in D.values())),key=str)
    print('extra letters',len(syms),syms[:16],flush=True)
    assert all(str(x)=='G01111M' for x in syms)
    assert not D[-6] and not D[-5] and D[-4]==-s.S.Half
    (results/'v20jric_last_det0.json').write_text(json.dumps(D,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':main()
