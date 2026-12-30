"""Join independent scrambled Sobol rules with the exact lower moments."""
from v20rfseven_guard import install
if __name__=='__main__': install(930)
from v20cmpure_conn import reps
from v20cmpure import save,np
from v20pure import read
import sys
groups=[(19,14,11713,19,2.1,2.5),(19,12,19313,22,1.75,2.0),(20,10,25973,23,1.7,2.35)]
def join(active=groups):
    details=[];seeds=set()
    for m,n,start,mode,p,q in active:
        label=f'v20cmpure_raw_{mode}_{p}_{q}_{m}_{start}'
        H=read(label)
        assert [m,mode,p,q]==[H[k]for k in ('m','mode','p','q')]
        X=H['replicas']
        assert [u['seed']for u in X]==list(range(start,start+n))
        assert not seeds.intersection(range(start,start+n))
        seeds.update(range(start,start+n))
        parts=np.array([v['mean']for v in X])
        a=parts.sum(1)
        assert np.allclose(a,[v['total']for v in X],rtol=0,atol=1e-12)
        assert abs(a.mean()-H['average'])<1e-12
        se=a.std(ddof=1)/np.sqrt(n)
        assert abs(se-H['se'])<1e-12
        details.append(dict(file=label,replicas=n,samples=2**m,
             mean=float(a.mean()),scramble_se=float(se),
             parts=parts.mean(0).tolist(),shift_half=float(a[n//2:].mean()-a[:n//2].mean())))
    # Equal weights across the three transformations, fixed without using
    # measured scatter for weighting. Scrambles are disjoint across groups.
    V=np.array([g['mean'] for g in details])
    w=V.mean();noise=np.linalg.norm([g['scramble_se']for g in details])/len(details)
    lo=read('v20cmpure_lower')['values']
    low=lo['18'];err=abs(low-lo['14'])
    all5=low+w
    v=read('v20cmpure_verify')
    diagnostics=dict(by_chart=details,lower_grids=lo,largest_grid_spread=float(np.ptp(V)),
        lower_last_change=err,main_poles=read('v20cmpure_lower')['poles'],
        raw_pole_residual_max=v['numeric_poles'],projection_validation='v20cmpure_verify.json')
    Q=dict(measure='6 int_0^1 dz z(1-z) H5_3g(z), a_s=alpha_s(Q)/(2 pi), Born normalized',
      color='FFF',scope='q qbar g g g including H5 soft and angular terms. Excludes identical-flavor exchange, H3 and H4.',
      H5_3g=float(all5),finite_integral=float(w),lower=float(low),scramble_se=float(noise),
      error='Standard error from independent Sobol scramblings, equal weights for the three parametrizations. Lower grids and between-map shifts are separate diagnostics. No certified bound.',
      diagnostics=diagnostics)
    save('',Q)
    print(Q,flush=True)
    return Q
if __name__=='__main__':
    if '--run'in sys.argv:
        for v in groups:reps(*v)
    else:join()

