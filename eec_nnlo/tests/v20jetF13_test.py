"""Coverage, cross-coordinate checks and independently integrated overlaps."""
import json
import sympy as s
from collections import Counter
from v20jetF13_partition import rows
from v20jetF13 import results,groups,series
from v20jetF13_seven import source

def read(name):
    return json.loads((results/f'v20jetF13{name}.json').read_text(encoding='utf8'))

def check():
    T=list(groups())
    assert len(T)==1224
    assert Counter(min(d[:4])<0 for k,j,l,x,d,c in T)=={True:606,False:618}
    raw=list(rows())
    P=read('_partition')
    assert Counter(c for c,*_ in raw)==P['counts']
    assert Counter((i,p,j)for c,i,p,j,*_ in raw)=={
        (tuple(x['I']),tuple(x['p']),tuple(x['J'])):x['count']for x in P['rows']}
    for label,count in [('',1324),('_af',2466)]:
        A=read(label)
        assert A['records']==count
        for kind in ('overlap','orthogonal','combined'):
            R=A[kind]
            for j,k in enumerate(A['powers']):
                val=sum(s.sympify(t['b'][j])for t in R if isinstance(t['J'],list))
                assert s.expand(val-s.sympify(R[0]['b'][j]))==0
                assert s.expand(val-(-1)**(k%2)*s.sympify(R[0]['epsilon'][j]))==0
    U=read('_af')['combined']
    V=read('')['combined']
    pick=lambda R:next(t['b']for t in R if t['I']==[13,15] and t['J']==[])
    assert all(s.expand(2*s.sympify(a)+s.sympify(b))==0 for a,b in zip(pick(U),pick(V)))
    A=read('_check')
    assert len(A['gaussian'])>=792
    assert all(t['scaled']<2e-10 for row in A.values()for t in row)
    T=read('_path')
    assert T['exact'] and T['coefficients']==42
    # I=7, disjoint edges. The reference uses Schwinger rays or leaf elimination.
    assert len(list(source()))==373
    R=json.loads((results/'v20jetline_7_FFf.json').read_text(encoding='utf8'))['rows']
    m=0
    for row in read('_seven_shared'):
        if not isinstance(row['J'],list):continue
        t,=[v for v in R if len(v['edges'])==2 and len(v['I'])==row['n']and v['J']==row['J']]
        m+=t['count']
        for l,u in enumerate(row['b']):
            assert s.expand(s.sympify(u)-s.sympify(t['b'].get(str(l-5),'0')))==0
    assert m==373
    print('FFf=1324 FAf=2466 angular and Schwinger controls passed, independent I=7 overlap=373')

if __name__=='__main__':check()
