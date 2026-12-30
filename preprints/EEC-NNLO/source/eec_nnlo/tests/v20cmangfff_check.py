"""Independent angle and measure checks for the FFF angular C crosscheck."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(890)
from v20cmangfff import *
from v20cmangfff_face import ex4,angular_data
def face_test(z):
    # Direct circle evaluation of the original FFF soft cut at fixed y,r.
    # Check the harmonic average, including the log of the regulating weight.
    r,y=np.meshgrid(np.array([.04,.19,.55,.91]),np.array([.12,.54,.81,.985]))
    r=r.reshape(-1,1);y=y.reshape(-1,1)
    n=2048
    phi=(np.arange(n)+.5)*np.pi/n
    def raw(phi):
        Y=y+0*phi;R=r+0*phi
        d,w=angular_data(z,4,0*R,Y,R,phi,'soft')
        return d,w(0)[...,0]
    t=np.sqrt(z)/(1+np.sqrt(1-z))
    a=(2*t*y/(1+t))**2
    d,w=raw(phi)
    e,h=raw(np.pi/2)
    direct=(d*w).mean(1)
    estimate=(((1+a)/(1-a))*h*(e+2*np.log1p(-a)))[:,0]
    scaled=float(max(abs(direct-estimate)/(1+abs(direct))))
    assert scaled<1.e-10,(z,scaled)
    return dict(n=n,fixed_y_and_r=len(y),scaled_error=scaled)
def angle_tests():
    record=get('v20cmangfff')
    assert len(record['fixed_H4'])==2
    ref=record['direct'];p,q=map(record['endpoints'].get,['small','back'])
    with mp.workdps(36):
        def limits(v):
            return sum(6*mp.mpf(c)*mp.quad(lambda x:(1-x)*mp.log(x)**i,[0,1]) for i,c in enumerate(v))
        sing=float(limits(p)+limits(q))
    assert abs(sing-record['singular_C'])<1.e-11
    table=record['fixed_H4'][-1]
    main=table['selected']
    z,w=np.array(main['angles']),np.array(main['weights'])
    x=np.log(z)-np.log1p(-z)
    assert max(abs(w-w[::-1]))<1.e-14
    assert abs(w@(x**2)-np.pi**2/3)<1.e-12
    dx={};total=0.
    for node,coef in zip(z,w):
        if (P/f'v20cmangfff_{node}_ex4_64.json').exists():
            a=get(f'v20cmangfff_{node}_ex4_64')
        elif (P/f'v20cmangfff_{node}_ex4_72.json').exists():
            a=get(f'v20cmangfff_{node}_ex4_72')
        else:continue
        dx[str(node)]=dict(weighted=a['weighted_shift'],moment=float(coef*a['weighted_shift']))
        if str(node)in table['points']:total+=dx[str(node)]['moment']
    soft=main['moments']['soft'];collinear=main['moments']['collinear']
    assert abs(soft+collinear+main['moments']['H4']-main['moments']['H4_raw'])<1.e-8
    changes=get('v20cm4')['diagnostic']['FFF']
    a=main['moments']
    allH=[q['moments']['H4']for q in table['rules']]
    summary=dict(corrected_extra_points=total,H4_before_extra_face=a['H4']-total,H4_after_extra_face=a['H4'],
                 direct=ref['H4'],direct_grid_diagnostic=changes,extra_moments=dx,
                 gap_after=a['H4']-ref['H4'],min_rule=min(allH),max_rule=max(allH),
                 control_H3=a['H3']-ref['H3'],control_soft=soft-ref['soft'],control_collinear=collinear-ref['collinear'])
    # Decompose only the angular estimate. H5 is the residual after independent
    # angular H3 and H4, not another direct five-particle integration.
    for row in record['angular_indirect']:
        assert abs(row['H3']+row['H4']+row['H5_by_difference']-row['total'])<1.e-10
    return dict(sing_by_quadrature=sing,difference=sing-record['singular_C'],H4=summary)
if __name__=='__main__':
    checks=angle_tests()
    checks['angles']={str(z):face_test(z)for z in [.25,.95,.99,.9975,.999375]}
    print(checks)
    save('v20cmangfff_check',checks)
