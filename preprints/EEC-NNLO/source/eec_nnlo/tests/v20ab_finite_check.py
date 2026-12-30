"""Run from the project root after compiling the two angular primitives."""
import numpy as np
from flint import arb,ctx
from v20ab_build import bind,ROOT
from v20ab_pp import integrate
from v20ab_mass import ps
from v20ab_full import exact_offset,poly,counter
from v20ab_table import data
from v20ab_kernel import op
from v20ab_series import taylor
import json
def check():
    ctx.dps=72
    ev=[.4,.15,.4,.05,.3]
    ref=op(*map(arb,ev),arb.sqrt,arb.log)
    ref=np.array([float(v) for l in ref for v in l])
    for wide in [True,False]:
        q=bind(wide)([ev])[0]
        assert np.max(np.abs(q-ref)/(1+np.abs(ref)))<1.e-13
    angle=data('table')['fixed_u_angular_tests']
    assert len(angle)==9
    assert max(abs(t['pp_removed_pole']) for t in angle)<1.e-11
    assert max(abs(t['pp_pull']) for t in angle)<1.5
    assert max(abs(t['ps_pull']) for t in angle)<3.5
    v=integrate(.5,.075,24,bind(True,True))/.075
    assert abs(v[-1])<3e-9
    assert abs(v[2]-18.7708178)<5.e-7
    r=ps(.5,.075,20,bind(False),1)
    assert abs(r+.20021009849505367)<1.e-9
    for z in [.01,.5,.99]:
        k,f=poly(z)
        h=-np.log(1.e-12)
        z0=h*((k[0]-f)-k[1]*h/2+k[2]*h*h/3)-2*counter(z,1.e-12,240)/3
        assert abs(z0-exact_offset(z))<1.e-6
    a=taylor(ev[:4],12,70)
    assert all(x.is_finite() for t in a for x in t)
    assert max(t['checks'][-1]['scaled_error'] for t in data('series'))<1.e-12
    assert max(t['GL_error'] for t in data('ppseries'))<1.e-8
    assert max(t['error'] for t in data('recoil_check'))<1.e-11
    assert max(t['delta_GL'] for t in data('offset'))<2.e-11
    q=data('open')['values']
    assert len(q)==9
    assert max(abs(v['delta_over_v2_se']) for v in q)<2
    for row in q:
        assert row['C_total'] is None
        assert row['FFf_L2'] is not None and np.isfinite(row['FFf_L2'])
        assert abs(sum(row[k] for k in ['VVX_Born_local','R','H_PP_PS','RR_SS','H_SS'])-row['FFf_L1'])<1.e-8
        assert abs(sum(row[k] for k in ['VVX_Born_local','R_L2','H_L2','RR_SS_L2','H_SS_L2'])-row['FFf_L2'])<1.e-8
    compat=abs(data('point_0.5_L1_28_16')['FFf']-data('point_0.5_L1_28_16_quick')['FFf'])
    assert compat<1.e-9
    report=dict(max_abs_PP_pole=max(abs(t['pp_removed_pole']) for t in angle),
                max_local_PP_CDR_difference=max(t['error'] for t in data('recoil_check')),
                max_QMC_pull_L2=max(abs(t['delta_L2_over_v2_se']) for t in q),
                PS_new_QMC_pull=data('ps_check')['difference_in_old_integrand_se'],
                max_abs_offset_difference=max(t['delta_GL'] for t in data('offset')),
                Gram_trigger_vs_fast_half=compat,all_nine_component_sums_checked=True)
    (ROOT/'results/v20ab_validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('PASS angular normalization, pole, zero-mass offset, analytic series, deterministic FFf assembly')
if __name__=='__main__':check()
