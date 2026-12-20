"""Exact projection identities and independent checks of the single-invariant contribution."""
import json
import sympy as s
from v20jetone import groups,results
from v20jetone_reduce import compile_rows,reduce_one
from v20jetone_angles import first,second

def data(tag):
    return json.loads((results/f'v20jetone_{tag}.json').read_text(encoding='utf8'))
def test():
    A=data('answer')
    assert A['powers']==list(range(-5,2))
    rows=list(groups())
    assert len(rows)==44 and sum(len(q[3])for q in rows)==7151
    assert sum(len(q[4])for q in rows)==1813
    assert {i for i,I,J,P,T in rows if T}=={84,85,87,88,89,90,91,92,93,94,99,100}
    for i,I,J,P,T in rows:
        assert A['audit'][str(i)]==dict(I=I,J=J,records=len(P),nonscaleless=len(T))
    for c in map(str,range(5)):
        for j,k in enumerate(A['powers']):
            total=sum(s.sympify(D[c][j])for D in A['by_group_b'].values()if c in D)
            assert s.expand(s.sympify(A['b'][c][j])-total)==0
            assert s.expand(s.sympify(A['epsilon'][c][j])-(-1)**abs(k)*total)==0
            assert not total.free_symbols
        assert A['epsilon'][c][0]=='0'
        assert A['epsilon'][c][1]==('5/2'if c=='2'else '0')
    assert max(row[0]for row in data('numeric')['worst'])<1.e-22
    assert max(row[0]for row in data('check')['values']['48'])<1.e-11
    assert max(first(1.37,.3,.4,1,24),first(2.37,.3,.4,2,24),second(1.27,1,24))<1.e-12
    T=data('rows')
    expected={(i,c,a,h,k):v for i,c,a,h,k,v in T['rows']}
    got={}
    for a,tab in compile_rows(T['cap']).items():
        for ((i,c),h,k),v in reduce_one(a,tab,T['cap']).items():got[i,c,a,h,k]=list(map(str,v.coeffs()))
    assert expected==got
    print('v20jetone: 7151 input rows, 1813 active, 32 group-color sums through epsilon^1 passed')
if __name__=='__main__':test()
