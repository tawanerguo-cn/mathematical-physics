"""Check which of the three complementary energies can occur in a hard jet.

No Taylor degree enters this test.  An angular label denotes its leading
pole only.  All loop pivots are included, even those giving lower poles.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_source import channels,read,write,results
from collections import Counter
from itertools import product

pair={3,5,6}
def options(E):
    if 5 in E and 6 in E:
        yield 0
    if 7 in E:
        yield 3
        if 5 in E:yield 5
        if 6 in E:yield 6

def inspect(E,N):
    E0={m&7 for m in E if m>=8}&pair
    I=[m for m in N if m<8]
    J=[m for m in N if m>=8]
    assert I and J
    for i,j,h in product(I,J,options(E)):
        m=(i^j)&7
        if not m:continue
        diffs={i^p for p in I}|{j^p for p in J}
        comp=tuple(sorted(pair&(E0|diffs|{m,h})))
        assert len(comp)<=2,(E,N,i,j,h,m,comp)
        yield (i,j,h,m,comp)

def run():
    records=[]
    by_length=Counter()
    by_angular=Counter()
    inputs=channels()
    assert len(inputs)==425
    for index,(g,ray,k,l,E,N,*tail) in enumerate(inputs):
        cases=list(inspect(E,N))
        by_length.update(len(r[-1])for r in cases)
        by_angular.update(r[2] for r in cases)
        records.append((index,g,ray,E,N,cases))
    obj=dict(scope='Hard RV, arbitrary Taylor order, possible leading loop and transverse poles.',
        lane_keys=['index','family','ray','E','N','cases'],case_keys=['i','j','angular','mass','complements'],
        lanes=len(inputs),cases=sum(by_length.values()),by_length=by_length,by_angular=by_angular,records=records)
    write(results/'v20r10_support.json',obj)
    print('lanes',len(inputs),'pivots and angular residues',sum(by_length.values()),by_length,by_angular)

if __name__=='__main__':run()
