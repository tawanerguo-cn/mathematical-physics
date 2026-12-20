"""FFF, Born-normalized dz at a_s^3. No endpoint distributions.
Use stored() for archived three-angle decomposition or evaluate() for new angles.
"""
from v20pure_comp import *
def finish(d,h3,h4,identity):
    v=d['H5_no_exchange'][-1]
    d.update(H3=h3,H4=h4,H5_exchange=identity,H5=v+identity,
             H5_3g=v,nu_residual=d['H5_no_exchange'][:-1])
    d['FFF']=h3+h4+d['H5']
    return d
def archived(z):
    key=str(z)
    if z==.5:
        fns=['v20pure_anchors_'+i for i in ('s10_8_14','s15_18_19','s18_20_22')]
        interior_ids=['p1','s1','s2']
    else:
        fns=[f'v20pure_comp_{z}_f{i}'for i in range(3)]
        interior_ids=['s0','s1']
    grid_ids=[f'v20pure_comp_{z}_{i}'for i in interior_ids]
    grids=list(map(read,grid_ids))
    faces=list(map(read,fns))
    values=[combine(z,grids[-1],d)for d in faces]
    d=values[-1]
    h4=read('v20pureH4')['points'][key]
    e=read('v20ident_'+{.25:'quarter',.5:'half',.75:'threequarter'}[z])
    g=read('v20puregg'+(''if z==.5 else'_'+key))
    h3=float(read('v20hard')['points'][key]['total'][0])
    finish(d,h3,h4['H4'],e['total_means'][-1][0])
    # Changes refer to holding all the other components fixed.
    ci=np.array([q['interior']for q in grids])
    ce=np.array([face_totals(q)[:,-1]for q in faces])
    sc=read('v20pure_det_'+key+'_10_'+('11_9_14'if z==.5 else'9_8_12'))['interior']
    trial=lambda a: dict(sum=a.sum(1).tolist(),changes=np.diff(a.sum(1)).tolist(),
                         last_absolute_change_sum=float(abs(a[-1]-a[-2]).sum()))
    d.update(stability=dict(H4=h4['stability_scale'],interior=trial(ci),endpoints=trial(ce),
             sine_check_chart10=sc-ci[-1,10],gg_scramble_se=g['scramble_se'][-1],
             exchange_scramble_se=e['shift_scatter_over_sqrt_count'][-1][0],
             exchange_last_change=e['total_means'][-1][0]-e['total_means'][-2][0],
             pole_checks=[r['H5_no_exchange']for r in values],
             log_shifts=values[-1]['crosscheck'],lattice_discrepancy=grids[-1]['leak']),
             archives=dict(interior=grid_ids,endpoints=fns))
    return d
def stored(z,verbose=False):
    a=read('v20pure_three')['points'][str(float(z))]
    return a if verbose else a['FFF']
def release():
    obj=dict(normalization='a_s=alpha_s(Q)/(2*pi), Born dz. Stripped non-singlet C_F^3.',
             scope='Matched three and four body plus both five-body cuts. Unshifted sums. Open angles only.',
             powers=[-4,-3,-2,-1,0],
             warning='Changes and replica scatter are diagnostics. No certified bound. See derivations/v20pure.md.',
             points={str(z):archived(z)for z in [.25,.5,.75]})
    export(obj,'v20pure_three')
    return obj
def matched_four(z,n,m):
    from v20pureH4 import cell,edgesum
    import v20virt_gpl
    ex=(1.14,1.02,1.64)
    raw=sum(cell(z,i,n,m,ex)['value']for i in range(6))
    cell_edges=edgesum(z,n,m,ex)[:,0]
    face=edgesum(z,28,18,(1.6,1.2,3.),True)[:,0]
    return float(raw+sum(face-cell_edges)-v20virt_gpl.evaluate(z)[:,0].sum())
def evaluate(z,level=1,*,H4=None,H5_exchange=None,verbose=False):
    """Direct open-angle estimator. 0 is for smoke tests only, 1 and 2 use
    successive finite grids. A single call can take several minutes.
    H4 and H5_exchange accept matched scalar contributions at this z."""
    import v20purefour,v20puregg,v20hard,v20ident
    from scipy.stats import qmc
    z=float(z)
    if not 0<z<1 or level not in (0,1,2):raise ValueError('expected 0<z<1 and level 0, 1 or 2')
    n,m,h,f,u,g,n4,m4=[(5,4,7,8,10,11,5,3),(7,6,10,13,18,14,8,4),(9,8,12,18,24,16,10,5)][level]
    B=interior(z,n,m,h)
    F=poles(z,f,f+2,f+4,scale=0,smooth=True,reduced=True)
    G=v20purefour.parts(z,u,mapping=3,az=-1 if z>.8 else 1)
    base=[1,-.75,.875,-.9375]
    soft=2*np.convolve(G[1,2,1:],np.convolve(base,base))[:4]
    estimates=[]
    for seed in range(3157,3157+2*(level+1)):
        x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(g)
        estimates.append(v20puregg.batch(x,tiny=1.e-40,power=2,mode=26,z=z).sum(1).mean(0))
    vals=(np.mean(estimates,axis=0)+soft).tolist()
    data=combine(z,B,F,vals,G.sum(1))
    H3=float(v20hard.evaluate(str(z))[0])
    if H4 is None:H4=matched_four(z,n4,m4)
    if H5_exchange is None:
        ids=[1701,1711,1721,1731,1741,1751][:2*(level+1)]
        report=v20ident.diagnostics(z,v20ident.DEFAULT,ids,min(g,14))
        H5_exchange=report['total_means'][-1][0]
        data['exchange_scramble_se']=report['shift_scatter_over_sqrt_count'][-1][0]
    data['gg_scramble_se']=(np.std(estimates,axis=0,ddof=1)/len(estimates)**.5).tolist()
    finish(data,H3,float(H4),float(H5_exchange))
    return data if verbose else data['FFF']
if __name__=='__main__':
    for z,row in release()['points'].items():
        print(z,row['H3'],row['H4'],row['H5_3g'],row['H5_exchange'],row['FFF'],
              row['nu_residual'],flush=True)
