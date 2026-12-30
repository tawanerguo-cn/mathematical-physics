"""All-color finite projections, selected bare poles and independent fan enumeration."""
import cdr_project5 as c
import cdrq5_check_angles as angles
from phase_mom3 import value,beta
from srv3_fan import analyze
import summary3
import rr_all3_check
import cdrs5
from singlet_rr3 import termsS
import cdr_decay_check as dc
from cdr_phase import *
from ibp_pp import pp
import json
def info(name):
    return json.loads((ROOT/'results'/(name+'.json')).read_text())
def test():
    mp.dps=45
    assert all(r["C_total"]=="INCOMPLETE" for r in summary3.assemble())
    assert len(list(summary3.assemble()))==9
    for n in (4,5):
        C=ctx(n);s=C.gens()
        P=s[0]**2*s[2]*s[3]*s[-2]
        for D in (4,F(9,2),6):
            p=Projection(D,n)
            assert p.inclusive(sum(s)**2)==1
            assert len(set(p.inclusive(P,i,j) for i,j in combinations(range(n),2)))==1
            if D==4:assert abs(value(P,n,0,1,'.39')-p.value(p.pair(P,0,1),'.39'))<mp.mpf('1e-37')
    assert len(analyze()['records'])==58 and info('srv3_hull')['matches_integer_enumeration']
    rr_all3_check.run(1)
    assert sum(termsS().values())==cdrs5.poly(4)[0]
    for J in (1,2):
        lap=info('cdrq5_all_inc'+('2' if J==2 else ''))['parts']
        for h in ((1,2) if J==1 else (1,7)):
            volume=prod(beta(2*h,j*h) for j in range(1,4))
            for fam,labels in c.labels.items():
                for name in labels:
                    if J==1:
                        data=c.load(fam)
                        stored=c.rows(data,name,F(h))
                    else:
                        r=info('cdr_J2_D'+str(2*h+2))['groups'][fam][name]
                        stored=read(r['rows'])
                    target=angles.evalh(lap[fam+'_'+name],h)
                    assert angles.moment(stored,h,1)==(target*volume/2,F(0))
    for rec in info('cdr_decay_pp')['points']:
        if rec['z']=='0.5':
            assert abs(mp.mpf(rec['laurent'][0])-pp('0.5')[0]*(-2 if rec['label']=='FFf' else 1)/3)<mp.mpf('1e-19')
    assert max(abs(p) for v in info('cdr_decay_check')['points'] for p in v['pull'])<3
    assert max(abs(r['pull']) for z in info('cdr_direct_iqsg') for r in z['records'])<3
    print('D-dimensional 4/5-body transforms, all-color J=1,2, fan and bare PP checks passed')
if __name__=='__main__':test()
