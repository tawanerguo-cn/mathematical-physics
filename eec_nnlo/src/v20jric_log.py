"""Size of the apparent terminal logarithm in degree eight."""
from v20jric_seed import initialX,results,sym
from v20rvjet_push import P
from v20jric_numeric import evalx
import json,sympy as s
from mpmath import mp
def run():
    G,T=initialX()
    W=json.loads((results/'v20jric_te7_moments.json').read_text(encoding='utf8'))['basis']
    V=s.Matrix(list(map(s.sympify,W[-1][-1])))
    R=sum((sym(M)for k,M in G[-1].next.items()if str(P[k])!='a^2 + a + 1'),s.zeros(V.rows))
    S=(R*V).applyfunc(s.expand)
    print('terminal raw',len([x for x in S if x]),len(S.free_symbols),flush=True)
    mp.dps=72
    Q={z:s.Float(str(evalx(str(z),265)),65)for z in S.free_symbols}
    M=[s.N(x.xreplace(Q),53)for x in S]
    obj=dict(log_exponent=8,nonzero_formal=sum(int(bool(x))for x in S),formal=[str(x)for x in S],
             nwords=len(Q),size=str(max(map(abs,M))),numeric=[str(x)for x in M])
    (results/'v20jric_te7_log.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    print('terminal log coeff',obj['size'])
if __name__=='__main__':run()
