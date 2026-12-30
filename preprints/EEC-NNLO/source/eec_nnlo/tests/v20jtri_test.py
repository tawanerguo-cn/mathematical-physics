"""Short regression for exact K3q;4 two-edge sums and independent checks."""
from collections import Counter
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20jtri_total import read,s,switch,cases
from v20jtri_num import compare

def test_tables():
    tab=read('_total')
    assert tab['powers']==list(range(-5,2))
    assert Counter({i:sum(a['records']for a in tab['inputs']if tuple(a['p'])==i and a['col']!=4)for i in [(0,2),(1,3)]})=={(0,2):759,(1,3):1211}
    for row in tab['inputs']:
        raw=cases(row['col'])[tuple(row['I']),tuple(row['p']),tuple(row['J'])]
        assert len(raw)==row['records']and {a[-1]for a in raw}=={row['id']}
    assert set(switch())=={6,7}
    for col,n,lead in [(0,314,(0,0,-s.S.One/9)),(1,734,(0,s.S(5)/3)),(2,922,(0,-s.S(5)/6)),(4,69,(0,0,-s.S(26)/9))]:
        ans=tab['total'][str(col)]
        assert ans['records']==n
        eps=list(map(s.sympify,ans['epsilon']))
        assert tuple(eps[:len(lead)])==lead
        partial=[list(map(s.sympify,k['b']))for k in tab['by_group_b']if k['col']==col]
        for j,t in enumerate(zip(*partial)):
            assert s.expand(sum(t)-s.sympify(ans['b'][j]))==0
            assert s.expand(sum(t)-(-1)**(j+1)*eps[j])==0
    assert read('')['epsilon']==tab['total']['4']['epsilon']

def test_cross():
    zero=['0']*7
    assert read('_cross')['differences']=={str(i):zero for i in (111,124,126)}
    assert read('_single')['difference']==zero
    assert read('_insert')=={str(ch):[[i,111,zero]for i in range(3)]for ch in (6,7)}
    for t in compare():
        assert t['angle_max_relative']<1.e-11
        assert t['w_max_scaled']<1.e-9

if __name__=='__main__':
    test_tables()
    test_cross()
    print('OK: K3q;4 I=13,15^k, 2039 records, four colors and independent cross-checks.')
