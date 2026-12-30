"""Cross-check on each angular branch, plus the k=1,2 geometry."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20endFAtwin import *
from v20endFAtable import twin
def check():
    for idx,c in ((105,0),(106,4)):
        D=ladder(idx,c)
        R=json.loads((results/f'v20jettwin_{idx}_rows.json').read_text(encoding='utf8'))
        assert D['rows']==[row for row in R['rows']if row[0]==c]
    for idx in (108,109,110):
        I,J,T=inputs()[idx]
        k=I.count(15)
        for c,b,X,D,n,d in T:
            z,m=geo(X,D,k)
            assert min(m)>=0 and z>=0 and sum(m)==3+len(J)
            assert sum(D)+z==len(I)-3
    parts,total=twin()
    assert s.expand(total['FAf'][1]+s.Rational(980879707,46656)-461*s.pi**4/3240-214159*s.zeta(3)/54-628009*s.pi**2/648)==0
    assert all(r[-5]==0 for r in total.values())
    assert total['FAf'][-3]==-s.Rational(4,3)
    assert all(c==0 for c in total['FFf'].values())
    print('PASS 105/106 angular reference, all 12813 integer geometries and five colors')
if __name__=='__main__':check()
