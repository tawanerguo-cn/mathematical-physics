"""Independent transport by Frobenius with complex-circle extraction."""
from collections import defaultdict
from time import perf_counter
from flint import acb as C,arb,fmpq as Q,ctx
import json
from v20rfsquare_exact import load,results
from v20jetsquare_numeric import functions,factor

def check(N=1,n=24,r='.003',M=122):
    ctx.prec=260
    D=load(N)
    A=json.loads((results/f'v20rfsquare_N{N}_answer.json').read_text(encoding='utf8'))
    L=defaultdict(lambda:[arb(0)for _ in A['powers']])
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp()if j not in (0,n//2)else C(r)*(1 if not j else -1)
        F=functions(b,M);B={a:factor(a,b)/b for a in (7,13)}
        for i,q in D.items():
            kind=q['I'][0]
            for x in q['rows'].values():
                V=C(0)
                for t,k,l,p in x['periods']:
                    H=C(0)
                    for v in reversed(p):H=H*b+C(Q(v))
                    V+=H*F[kind][t,0]*(F[0][k][l,0]if kind==7 else 1)
                V*=B[kind]
                assert V.is_finite()
                dest=L[i,x['c'],tuple(x['edge'])]
                for s,m in enumerate(A['powers']):dest[s]+=(V*b**(-m)).real*(1 if j in (0,n//2) else 2)/n
    import sympy as sy
    errors=[]
    for x in A['by_edge']:
        key=x['i'],x['c'],tuple(x['edge'])
        vals=L[key]
        for m,p,u in zip(A['powers'],x['b'],vals):
            ref=arb(str(sy.N(sy.sympify(p),52)))
            err=float(abs(u-ref)/(1+abs(ref)))
            errors.append((err,*key,m,u.mid().str(26,radius=False)))
    assert len(errors)==len(L)*len(A['powers'])
    data=dict(N=N,complex_nodes=n,radius=r,M=M,edge_colors=len(L),coefficients=len(errors),
        scope='Independent Frobenius comparison, same rational reductions. Absolute error divided by 1+|reference|.',
        worst=sorted(errors,reverse=True)[:10])
    (results/f'v20rfsquare_N{N}_numeric.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print('complex',len(errors),data['worst'][:3],flush=True)
    assert max(e[0]for e in errors)<1e-22
if __name__=='__main__':check()

