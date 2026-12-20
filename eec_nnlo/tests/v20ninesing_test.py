"""Check the nine measurements and all recorded scramble standard errors."""
import sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20ninesing import guard,RESULT,read
if __name__=='__main__':guard()
from v20ninesing_join import assemble,ANGLES,SIDES,KEYS
from statistics import stdev,mean
def check():
    T=read(RESULT/'v20nine_S.json')
    C=read(RESULT/'v20ninesing_checks.json')
    assert assemble(True)==T
    assert list(T['points'])==list(ANGLES)
    assert [T['points'][z]for z in ANGLES]==T['S']
    for z in ANGLES:
        d=T['points'][z];A=C['points'][z]
        assert d['z']==float(z) and d['total']==A['high']['S'] and d['low']==A['low']['S']
        assert abs(d['total']-d['low'])==d['abs_delta']
        assert math.isclose(40*d['total']/99,d['SU3_nf5'],abs_tol=1.e-15)
        for k in ('low','high'):
            v=A[k]
            assert math.isclose(math.fsum(v[t] for t in KEYS),v['S'],abs_tol=2e-15)
            if z not in SIDES:continue
            r=A['raw'][v['sources']['RR']]
            rows=[math.fsum(t[:3])for t in r['per_seed']]
            assert len(rows)==r['rep']
            assert math.isclose(mean(rows),v['RR'],abs_tol=2e-15)
            assert math.isclose(stdev(rows)/len(rows)**.5,v['rr_sampling_se'],abs_tol=2e-15)
            assert math.isclose(r['phase']-r['phase_exact'],v['rr_phase_error'],abs_tol=2e-15)
            if v['sources']['Bqq'].startswith('Bqq'):
                assert A['raw'][v['sources']['Bqq']]['residual']<1e-5
    assert abs(T['points']['0.9']['alternate_RR_difference'])<0.002
    assert abs(T['points']['0.9']['comparison_difference'])>3*T['points']['0.9']['comparison_combined_se']
    assert max(T['points'][z]['GP_crosscheck_abs']for z in SIDES)<1e-4
    assert C['points']['0.01']['raw']['Bqq0']['residual']>400
    assert T['points']['0.01']['Bqq_transport_residual']<1e-8
    assert all(T['points'][z]['Bqq_transport_accepted']==(z in ('0.01','0.05','0.99')) for z in SIDES)
    assert abs(C['points']['0.5']['raw']['spin1']['Bqq']-C['points']['0.5']['high']['Bqq'])<2e-6
    print('nine S checks ok')
if __name__=='__main__':check()
