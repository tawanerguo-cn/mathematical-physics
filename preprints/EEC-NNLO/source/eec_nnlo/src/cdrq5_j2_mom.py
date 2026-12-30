"""J=2 exact angular moments, independent test of projection against the Lorentz-cone result."""
from cdrq5_check_angles import F,ROOT,json,moment,evalh,encode,beta,prod,mp
from cdr_phase import Projection,read
from phase_mom3 import evaluate
import time,sys
def run(D):
    start=time.time()
    assert D%2==0 and D>=4
    h=(D-2)//2
    mp.dps=130
    U=Projection(D)
    v5=prod(beta(2*h,j*h) for j in range(1,4))
    ref=json.loads((ROOT/'results/cdrq5_all_inc2.json').read_text())
    groups=json.loads((ROOT/f'results/cdr_J2_D{D}.json').read_text())['groups']
    table={};total={k:[F(0),F(0)] for k in ref['total']}
    for name,symbolic in ref['parts'].items():
        family,k=name.split('_')
        row=groups[family][k]
        q=read(row['rows'])
        m=[moment(q,h,p) for p in range(3)]
        expected=evalh(symbolic,h)
        assert m[1]==(v5*expected/2,F(0))
        assert F(row['inc_unit_volume'])==expected
        w=(m[1][0]-m[2][0],m[1][1]-m[2][1])
        for i in range(2):total[k][i]+=w[i]
        # Independent integer-parameter Gauss evaluation for the nine supplied finite-precision values.
        u=2*h+1
        transformed={(e,u+l,2*u+2*h+r):v for (e,l,r),v in q.items()}
        y={z:U.factor(z)*evaluate(transformed,z) for z in row['angles']}
        err=max(abs(mp.mpf(t)/y[z]-1) for z,t in row['angles'].items())
        assert err<mp.mpf('1e-24'),err
        print(D,name,len(q),m[1][0],mp.nstr(err,5),time.time()-start,flush=True)
        table[name]=dict(moments=list(map(encode,m)),z_one_minus_z=encode(w),unit_volume_inclusive=str(expected),
                         max_reldiff_28digits=mp.nstr(err,8))
    data=dict(J=2,D=D,units='dPi5 included, fixed Born 1/4. No norm(). Finite J only. moments [1,z,z^2].',
              parts=table,total_z_one_minus_z={k:encode(x) for k,x in total.items()})
    (ROOT/f'results/cdrq5_j2_D{D}.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':
    for D in map(int,sys.argv[1:] or [4,16]):run(D)
