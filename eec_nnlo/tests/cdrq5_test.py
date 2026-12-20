"""Fast FFf/FAf regression. Includes genuine six-dimensional external momenta."""
import numpy as np
import cdrq5 as c
from cdrq5_check import integer_event,cliff,event
from phase_mom3 import F,ctx,ROOT
import abrr_tree as b
import json
def test_cdrq5():
    data=c.load()
    assert len(data['diagrams'])==16 and len(data['pairs'])==136
    assert len(data['kernels'])==135 and sum(map(len,data['kernels']))==21734
    assert max(n for d,n,i,w in c.blocks())==3
    p,s=integer_event()
    t=b.sums(p)
    ref=np.array([t['CF2f'],t['CFCAf']])/32
    assert np.max(abs(c.numeric(b.inv(p))-ref))<1e-10*np.max(abs(ref))
    cf=cliff(event(np.random.default_rng(113831),6),1)
    assert cf['poly']<1e-10
    D=F(7,2)
    exact=(F(7266494,284765625),F(-1462307,284765625))
    assert c.numeric(s,D,1)==exact
    P=c.poly(D,1)
    assert tuple(z(*s) for z in P)==exact
    for perm in [(1,0,2,3,4),(0,1,3,2,4)]:
        gens=ctx(5).gens()
        ordered=[gens[c.PAIRS.index(tuple(sorted((perm[i],perm[j]))))] for i,j in c.PAIRS]
        assert all(U.compose(*ordered)==U for U in P)
    tables=json.loads((ROOT/'results/cdrq5_all_inc.json').read_text())
    from cdrq5_check_angles import evalh
    assert evalh(tables['parts']['q_FFf'],1)==F(1093,29400)
    assert evalh(tables['parts']['q_FAf'],1)==-F(137,16800)
    from phase_mom3 import beta
    def read(name):return json.loads((ROOT/f'results/cdrq5_{name}.json').read_text())
    def moment_checks(table,h,rows):
        vol=c.prod(beta(2*h,j*h) for j in range(1,4))
        assert len(table['parts'])==len(rows)==9
        for name,val in table['parts'].items():
            f=rows[name]['moments'][1]
            assert F(f['zeta2'])==0 and F(f['one'])*2==evalh(val,h)*vol
        for k in table['total']:
            parts=sum((evalh(v,h) for name,v in table['parts'].items() if name.split('_')[1]==k),F(0))
            assert parts==evalh(table['total'][k],h)
    for h,t in read('all_moments')['checks'].items():
        moment_checks(tables,int(h),t['parts'])
    for D in [4,16]:
        u=read(f'j2_D{D}')['parts']
        moment_checks(read('all_inc2'),(D-2)//2,u)
        assert max(float(t['max_reldiff_28digits']) for t in u.values())<1e-24
    print('63 exact first moments verified across 9 source channels and 7 settings')
    print('CDR projection, symmetry, bare spin sum and inclusive constants OK')
if __name__=='__main__':test_cdrq5()
