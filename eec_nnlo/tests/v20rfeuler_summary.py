"""Assemble the ten solved tree projections and check the stored color relations."""
import sympy as s
from v20rfeuler_run import checkpoint,summary,save,guard,records,results,bank,rank
if __name__=='__main__':
    guard(900)
    K=checkpoint()
    expected=set(records())
    assert set((v['idx'],v['c'])for v in K['totals'].values())==expected
    assert len(K['rows'])==2*len(expected)
    A=bank()
    for (i,e),P in A.items():
        for c,W in rank({c:T for c,(k,T)in P.items()}).items():
            for j in range(-7,1):
                x=lambda c:s.sympify(K['rows'][f'{i}_{e}_{c}']['b'].get(str(j),'0'))
                assert s.expand(x(c)-sum(s.Rational(str(q))*x(m)for m,q in W.items()))==0
    summary(K,A)
    assert K['complete']
    K['b_numbers']={}
    for key,row in sorted(K['totals'].items()):
        i,c=row['idx'],row['c']
        u=K['b'][str(i)][str(c)]
        for j in range(-7,1):
            t=sum(s.sympify(K['rows'][f'{i}_{e}_{c}']['b'].get(str(j),'0'))for e in [0,3])
            assert s.expand(t-s.sympify(u.get(str(j),'0')))==0
        assert all(-4<=int(j)<=0 or not s.sympify(v)for j,v in u.items())
        K['b_numbers'][key]={j:str(s.N(s.sympify(v),30))for j,v in u.items()}
        print(key,' '.join(str(s.N(s.sympify(u.get(str(j),'0')),11))for j in range(-4,1)),flush=True)
    save(K)

