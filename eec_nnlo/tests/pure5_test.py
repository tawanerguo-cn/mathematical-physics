"""Quick regressions plus a rational non-degenerate phase-space point."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from pure5_bg import *
from pure5_archive import kernels,casimirs
from pure5_num import closed,read,mp
from fractions import Fraction
import json
def run():
    K,_=kernels()
    # Five integral lightlike vectors sum to (24,0,0,0)
    p=np.array([[5,3,4,0],[5,-3,4,0],[8,0,-8,0],[3,0,0,3],[3,0,0,-3]],int)
    assert np.all(p.sum(axis=0)==[24,0,0,0])
    assert np.all(np.diag((p*eta)@p.T)==0)
    y=(2*(p*eta)@p.T).astype(object)*Fraction(1,24**2)
    got=casimirs(K,y)
    W,w=gram(p.astype(float)/24)
    a,b,c=antenna(W).sum(axis=0)/8
    c/=6
    est=[c/24,(b-3*c)/48,(a-b+2*c)/96]
    err=max(abs(float(q)-r)/(1+abs(r)) for q,r in zip(got,est))
    assert err<1.e-12 and all(isinstance(q,Fraction) for q in got)
    print('rational',list(map(str,got)),'relative',err)
    mp.mp.dps=55
    grid=read('pure5_grid.json')
    assert len(grid)==9
    for z,row in grid.items():
        for aa,bb in zip(closed(z),row['direct']):
            for x,y in zip(aa,bb):assert abs(x-mp.mpf(y))<mp.mpf('1e-35')
    print('nine PP points OK')
    assert max(read('pure5_check.json')['maxerr'].values())<1.e-10
    print('event checks OK')
    (ROOT/'results/pure5_rational.json').write_text(json.dumps(dict(integers=p.tolist(),denominator=24,
                       columns=['FFF','FFA','FAA'],exact=list(map(str,got)),error=err),indent=2)+'\n')
if __name__=='__main__':run()
