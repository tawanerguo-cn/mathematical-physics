"""Offline sanity checks on the 5-body singlet QMC. No external code needed."""
from pathlib import Path
import json
import numpy as np
OUT=Path(__file__).resolve().parents[1]/'results'

def test_spin_sum():
    a=json.loads((OUT/'reference_rr_checks.json').read_text())
    assert max(a[k] for k in ('real_ld_vs_spinor','real_ld_permutations','estimator_ld_vs_spinor'))<1e-7
    assert a['max_abs_mean_shift_ld_dp']<1e-9
    assert max(abs(x) for x in a['soft_residual_x_1e_3_5_7'][2::3])<1e-4

def test_rr_qmc():
    data=[]
    for label in ('main','alt','boundary'):
        a=json.loads((OUT/f'reference_rr_{label}.json').read_text())
        assert a['completed']==a['replicates']
        x=np.array(a['per_seed'])
        assert np.isfinite(x).all()
        np.testing.assert_allclose(x[:,3:].mean(1),x[:,2],atol=1e-13)
        val=x.mean(0)
        err=x.std(axis=0,ddof=1)/np.sqrt(len(x))
        np.testing.assert_allclose(val,a['stages'][-1]['mean'])
        np.testing.assert_allclose(err,a['stages'][-1]['se'])
        assert abs(val[0]-1/12)<5*err[0]
        assert max(err[1:])<.01
        data.append((val,err))
    v,e=data[0]
    for a,b in data[1:]:
        assert np.max(abs(v-a)/np.hypot(e,b))<5
if __name__=='__main__':
    test_spin_sum()
    test_rr_qmc()
    print('5-body singlet spin sum, soft test and scrambled-Sobol checks passed')
