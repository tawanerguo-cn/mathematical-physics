"""Recheck the exact 105--107 sum and independent validation tables."""
import json
import sympy as s
from v20jettwin_ang import group,geo,results

def read(tag):
    return json.loads((results/('v20jettwin_'+tag+'.json')).read_text(encoding='utf8'))
def test():
    d=read('answer');audit=d['audit']
    assert d['powers']==list(range(-5,2))
    assert list(map(int,audit))==[105,106,107]
    assert sum(v['count']for v in audit.values())==1828
    for i in (105,106,107):
        J,T=group(i)
        q=read(str(i)+'_answer')
        assert audit[str(i)]==dict(I=[13,14],J=J,count=len(T),by_color=[sum(row[0]==j for row in T)for j in range(5)])
        assert set(q['b'])==set(str(t[0])for t in T)
        for c,j,X,D,p,v in T:
            _,m=geo(X,D)
            assert sum(m)==3+len(J) and min(m)>=0 and m[2]+m[3]<=3
        for c,V in q['b'].items():
            assert len(V)==len(q['powers'])
            assert ['0']*(7-len(V))+V==d['by_group_b'][str(i)][c]
            for k,v in enumerate(V):
                expected=s.sympify(v)*(-1 if q['powers'][k]%2 else 1)
                assert s.expand(expected-s.sympify(q['epsilon'][c][k]))==0
    for c in range(5):
        for j in range(7):
            t=sum(s.sympify(row.get(str(c),['0']*7)[j])for row in d['by_group_b'].values())
            assert not t.free_symbols
            assert s.expand(t-s.sympify(d['b'][c][j]))==0
            assert s.expand((-1)**(j+1)*t-s.sympify(d['epsilon'][c][j]))==0
    assert d['b'][3]==['0']*7
    assert d['b'][2][1]=='11/8' and d['b'][4][2]=='2/3'
    d1=read('check')
    assert set(d1)=={'105','106','107'}
    assert max(v for case in d1.values()for v in case['errors'][-1])<1e-11
    assert read('107_answer')['series_check']['absolute_drift']<1e-50
    tests=read('identity')
    assert all(row['b']==tests['105']['b']for row in tests.values())
    assert read('angular_checks')['two_external_pole_rational_identities']==18
    ep=read('107_endpoint')
    assert ep['cases']==[[j,k]for k in range(2)for j in range(3)] and not ep['residual']
    print('OK: 1828 raw rows, 10 nonempty group/color entries, three detector-frame checks, common-denominator and endpoint identities')
if __name__=='__main__':test()
