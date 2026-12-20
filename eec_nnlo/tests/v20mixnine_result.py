"""End-to-end diagnostics, including correlations and deterministic changes."""
from v20mixnine_release import *
def check(z,d):
    err=abs(d['FFA']-(d['H3']+d['H4']+d['H5_3g']+d['H5_exchange']))
    assert err<2e-8
    assert abs(stored(z,legacy=True)-d['FFA'])<1e-10
    y=sum(array(a)for a in d['raw_parts'].values())+sum(array(a)for k,a in d['counter'].items()if k!='sum')
    assert np.max(abs(y-np.r_[d['nu_residual'],d['H5_3g']]))<2e-8
    S=d['stability'];DG=d['diagnostics']
    pole=array(S['no_pole_control'][:-1])
    se=array(S['no_pole_control_se'][:-1])
    if 'H5_np5b'in d:
        p=d['H5_np5b']
        diff=p['difference']/hypot(p['scramble_se'],d['scramble_se']['combined'])
    else:diff=None
    raw,fn=source(z);P,G,C=samples(raw)
    assert abs(stats(C)[1]-d['scramble_se']['GG'][-1])<1.e-7
    assert np.max(abs(stats(P)[1]-array(d['scramble_se']['P'])))<1.e-8
    approx=DG['gg_direct'][-1]+18*(DG['gg_direct'][-2]-d['raw_parts']['GG'][-2])
    assert abs(approx-d['raw_parts']['GG'][-1])<1e-8
    assert abs(DG['gg_direct_minus_control']-DG['gg_direct'][-1]+approx)<1e-8
    assert abs(d['H5']-d['H5_3g']-d['H5_exchange'])<2e-8
    return dict(z=z,algebra_error=err,uncontrolled=pole.tolist(),
                uncontrolled_se=se.tolist(),uncontrolled_over_se=(pole/se).tolist(),
                independent_map_over_se=S['reference_delta']/S['reference_combined_se'],
                independent_subtraction_over_se=diff,
                h4_abs_sum=(S['H4_last_cell_changes'] or 0)+S['H4_last_face_change'],
                grid_change=S['grid_change']['total'],lint_change=S['lint_change'])

def run_all():
    rep=read('v20mixnine');tab=rep['points']
    for z,d in read('v20mix_three')['points'].items():assert tab[z]==d
    points={}
    for z in ZSET:
        d=check(z,tab[str(z)])
        print(z,d)
        points[str(z)]=d
    cov=covar(tab)
    for part in ['P','GG']:
        s=array(cov['parts'][part])
        q=array(rep['side_covariance_H5_3g']['parts'][part])
        assert np.max(abs(s-q))<1e-8
        v=array([tab[str(z)]['scramble_se'][part][-1]for z in ZSET])
        assert np.max(abs(np.sqrt(np.diag(s))-v))<1e-7
        assert np.linalg.eigvalsh(s).min()>-1e-8
    u=array(rep['side_covariance_H5']['matrix'])
    np.testing.assert_allclose(np.sqrt(np.diag(u)),[tab[str(z)]['scramble_se']['combined']for z in ZSET],
                               rtol=1e-11,atol=1e-8)
    np.testing.assert_allclose(u,u.T,rtol=1e-13,atol=1e-8)
    save(ROOT/'results/v20mixnine_result.json',dict(points=points))
if __name__=='__main__':run_all()
