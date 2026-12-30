"""Combine the direct C moment and the paired angular-projection checks."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex import np,save,read,RESULTS

COL=['FFF','FFA','FAA']
MAIN='v20cmex_77190_18_16.json'
ALT='v20cmex_88700_17_8.json'
PAIR='v20cmex_angle_333120_16_16.json'
SHIFT='v20cmex_shift_91600_17_12_140.json'
LOW=['v20cmex_transfer_'+grid+'_4.json' for grid in ['16_9','24_13','32_17']]


def estimate(v,cov):
    y=np.asarray(v)
    s=np.sqrt(cov.diagonal())
    assert np.allclose(y@[1,2,4],0,atol=1.e-10)
    assert np.allclose(cov@[1,2,4],0,atol=1.e-10)
    return dict(total=y.tolist(),stderr=s.tolist(),covariance=cov.tolist())


def difference(v,cov):
    return dict(**estimate(v,cov),residual_over_se=(v/np.sqrt(cov.diagonal())).tolist(),
                quadratic_form=float(v@np.linalg.pinv(cov,hermitian=True)@v),
                rank=int(np.linalg.matrix_rank(cov)))


def summary():
    a,b,p,s=map(lambda name:read(RESULTS/name),[MAIN,ALT,PAIR,SHIFT])
    samples=[a['results'],b['results'],p['replicas'],s['replicas']]
    seeds=[r['seed']for sample in samples for r in sample]
    assert len(set(seeds))==len(seeds)
    assert (p['mode']&129)==(s['mode']&129) and (p['mode']&63)==(a['mode']&63)
    lo=[read(RESULTS/name)for name in LOW]
    x=np.array(a['with_transfer'][-1]);A=np.array(a['covariance'])[:3,:3]
    y=np.array(b['with_transfer'][-1]);B=np.array(b['covariance'])[:3,:3]
    volume=np.array(a['local_means'][-1][3:])
    se=np.array(a['standard_error'][-1][3:])
    E4=np.array([r['transfer']['8'][0]for r in lo])
    out=dict(scope='C moment of identical interference only in H5. Born, dz, (alpha_s/(2*pi))^3. No singlet.',
             colors=COL,**estimate(x,A),source=MAIN,scrambles=a['repetitions'],power=a['power'],
             local=a['local_means'][-1][:3],E4=a['E4'],E3=a['E3'],w_max=1,
             last_doubling=(x-a['with_transfer'][-2]).tolist(),
             E4_grids=LOW,E4_sequence=E4.tolist(),E4_last_change=(E4[-1]-E4[-2]).tolist(),
             normalization=dict(order=['volume','C_weighted_volume'],exact=a['volume_exact'],
                                sample=volume.tolist(),stderr=se.tolist(),pull=((volume-a['volume_exact'])/se).tolist()),
             binary128_peak_replay_max_absolute_difference=max(r['difference']for r in a['results']),
             alternate=dict(source=ALT,w_max=1/16,**estimate(y,B)),alternate_minus_main=difference(y-x,A+B),
             warning='Empirical scatter of independent scrambles only. No clipping or event rejection. Quadrature changes, tail uncertainty and roundoff are not included.')
    save(RESULTS/'v20cmex.json',out)

    u=np.array([r['means']for r in p['replicas']])
    m=len(u)
    direct,angular=np.array(p['with_transfer'])
    d=u[:,1]-u[:,0]
    D=np.cov(d.T)/m
    C=np.cov(u.reshape(m,6).T)/m
    assert np.allclose(d.mean(0),angular-direct)
    assert np.allclose(D,C[:3,:3]+C[3:,3:]-C[:3,3:]-C[3:,:3])
    shift=np.array(s['C'])
    S=np.array(s['correction_covariance'])[-3:,-3:]
    q=np.array([r['prefix'][-1][-1]for r in s['replicas']])
    soft=q[:,0];g=q[:,1];triple=q[:,2]
    parts=np.column_stack([soft,-.5*soft-2*g,g,triple,-.5*triple,0*triple])
    assert np.allclose((parts[:,:3]+parts[:,3:]).mean(0),shift)
    report=dict(scope='C moment. Integrate all z with 6z(1-z). Transfer terms are common to both paths.',
        colors=COL,paired_source=PAIR,independent_shift_source=SHIFT,independent_direct_source=MAIN,
        paired_order=['direct','legacy_angle'],paired_covariance=C.tolist(),direct=estimate(direct,C[:3,:3]),
        legacy_angle=estimate(angular,C[3:,3:]),legacy_minus_direct=difference(angular-direct,D),
        correction=estimate(shift,S),correction_parts_order=['soft','triple'],
        correction_parts=parts.mean(0).reshape(2,3).tolist(),
        correction_parts_covariance=(np.cov(parts.T)/len(parts)).tolist(),
        corrected_angle=estimate(angular+shift,C[3:,3:]+S),
        corrected_minus_direct=difference(angular+shift-direct,D+S),
        corrected_minus_independent_direct=difference(angular+shift-x,C[3:,3:]+S+A),
        warning='All matrices are covariances of means. Quadratic forms use the pseudoinverse on the two color dimensions. No chi-square distribution is assumed.')
    save(RESULTS/'v20cmex_penetration.json',report)
    for title,r in [('main',out),('paired before',report['legacy_minus_direct']),
                    ('paired after',report['corrected_minus_direct']),
                    ('unpaired after',report['corrected_minus_independent_direct'])]:
        print(title,r['total'],r['stderr'],r.get('quadratic_form',''))
    return out,report


if __name__=='__main__':summary()
