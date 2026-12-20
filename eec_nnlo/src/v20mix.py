"""Pointwise mixed-color open-angle observable, Born-normalized d/dz at a_s^3.
Use stored(z) for archived values, or evaluate(z) for a fresh computation.
"""
from v20mixcounter import ROOT,insertion,read,mul,np,json,projection
from v20mixqmc import addback,one
from functools import lru_cache
from math import factorial
def tri():
    return np.array(read('v20mixtri')['decimals'],float)
def array(x):
    return np.asarray(x,dtype=float)
def report(z,PA,GF,Sg,reps,gg,ggse,H3,H4,exchange,ese,n=26):
    p=array(PA);q=array(reps)
    c,checks=insertion(z,p.sum(1),GF,Sg,tri(),n=n)
    shift=addback(p[1,1])
    qsum=q.sum((1,2))
    mse=qsum.std(0,ddof=1)/len(q)**.5
    tags=np.split(q.mean(0).sum(1),[3,5])
    cuts={k:v.sum(0)for k,v in zip(['PP','Pgamma','Pi_residual'],tags)}
    cuts['Pi_AP']=shift
    cuts['GG']=np.r_[0,gg]
    R=sum(cuts.values())
    residual=R+array(c['sum'])
    H5=float(residual[-1]+exchange)
    ggse=np.r_[0,ggse]
    se=np.sqrt(mse**2+ggse**2)
    drift={str(w):float(sum(residual[4-j]*w**j/factorial(j) for j in range(5)))for w in [0,3,6,9,12]}
    return dict(z=z,H3=float(H3),H4=float(H4),H5_3g=float(residual[-1]),H5_exchange=float(exchange),H5=H5,
                FFA=float(H3+H4+H5),raw=R.tolist(),raw_parts={k:v.tolist()for k,v in cuts.items()},
                counter=c,checks=checks,nu_residual=residual[:-1].tolist(),log_scale_test=drift,
                scramble_se=dict(P=mse.tolist(),GG=ggse.tolist(),no_exchange=se.tolist(),exchange=float(ese),
                                 combined=float(np.hypot(se[-1],ese))))

def archived(z,*,n=26,insert=20,qtag=None,ggtag=None,h4=8):
    z=float(z);key=str(z)
    if not qtag:
        qtag='16_3418' if z==.5 else key+'_16_3424'
    if not ggtag:
        ggtag=key+{.25:'_17_83147_443',.5:'_19_273690_187',.75:'_17_95237_443'}[z]
    pa='v20mixfour_'+key+'_24'
    ins=f'v20mixinsert_ordered_{z}_{insert}'
    ident='v20ident_'+{.25:'quarter',.5:'half',.75:'threequarter'}[z]
    hname='v20virt_psummary'if z==.5 else f'v20mixH4_{z}_{h4}_{h4//2}'
    H4=read(hname)['H4'][1]
    I=read(ident)
    Q=read('v20mixqmc_'+qtag)
    G=read('v20mixgg_'+ggtag)['estimate']['total']
    H3=float(read('v20hard')['points'][key]['total'][1])
    GF=read('v20purefour')['points'][key]['estimates'][-1]['series']
    obj=report(z,read(pa)['parts'],GF,read(ins)['series'],Q['replicas'],G['mean'],G['stderr'],
               H3,H4,I['total_means'][-1][1],I['shift_scatter_over_sqrt_count'][-1][1],n=n)
    obj['sources']=dict(GA=pa,GF='v20purefour',Sg=ins,tri='v20mixtri',Q='v20mixqmc_'+qtag,GG='v20mixgg_'+ggtag,
                        H3='v20hard',H4=hname,identity=ident)
    comp=next(v['result']for v in read('v20np5b_table')['points']if v['z']==z and v['color']=='FFA')
    obj['H5_np5b']=dict(value=comp['H5'],scramble_se=comp['scramble_se'],difference=obj['H5']-comp['H5'])
    return obj

def stored(z,verbose=False,*,legacy=False):
    """The default table includes the exchange normal-rescaling correction."""
    key=str(float(z))
    if not legacy:
        d=read('v20mixnine_corrected')['points'][key]
    elif key in ('0.25','0.5','0.75'):
        d=read('v20mix_three')['points'][key]
    else:
        d=read('v20mixnine')['points'][key]
    return d if verbose else d['FFA']
def emit(name,points):
    obj=dict(scope='Stripped C_F^2 C_A, Born-normalized d/dz at a_s^3, a_s=alpha_s(Q)/(2 pi), 0<z<1.',
             powers=list(range(-4,1)),warning='Empirical replica scatter only. Quadrature changes and pole residuals are separate diagnostics. No rigorous bound.',
             points=points)
    (ROOT/f'results/{name}.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return obj
def pilot():
    points={}
    for z in [.25,.5,.75]:
        p=archived(z,n=20);points[str(z)]=p
        print(z,p['H5_3g'],p['H5'],p['FFA'],p['nu_residual'],p['scramble_se']['combined'],flush=True)
    return emit('v20mix_pilot',points)

def matched_four(z,n,m):
    from v20virt_pscan import guarded,edgesum,evaluate
    ex=(1.12,1.03,1.5)
    raw=np.array([guarded(z,j,n,m,ex)['cell']for j in range(6)])
    face=edgesum(z,30,21,(1.60,1.2,3.),True)
    return float((raw-edgesum(z,n,m,ex)+face)[:,1].sum()-evaluate(z)[:,1].sum())
def evaluate(z,level=1,*,H4=None,H5_exchange=None,verbose=False):
    """A fresh estimate on 0<z<1. Level 0 is a wiring/smoke test.
    Levels 1 and 2 can take minutes. No pretabulated physical spectrum is used.
    """
    import v20hard,v20mixinsert,v20mixgg,v20mixfour,v20purefour,v20ident
    from v20mixnine import remapgg
    from scipy.stats import qmc
    z=float(z)
    if not 0<z<1 or level not in (0,1,2):raise ValueError('expected 0<z<1 and level 0, 1 or 2')
    n,nr,n4,m4,count=[(6,9,4,3,2),(15,14,7,4,4),(23,17,10,5,6)][level]
    az=-1 if z>.8 else 1
    PA=v20mixfour.parts(z,n,mapping=3,az=az)
    GF=v20purefour.evaluate(z,n,mapping=3,az=az)
    Sg=v20mixinsert.evaluate(z,n,mapping=3,az=az,ordered=True)
    soft=np.convolve(2*PA[1,2,2:],np.convolve([1,-.75,.875],[1,-.75,.875]))[:3]
    Q=[];gg=[]
    pmap=123 if z<.2 else 59 if z>.8 else 27
    gmap=12731 if z<.2 else 1467 if z>.8 else 187
    for j in range(count):
        q,_=one(z,nr,12900+j,mode=pmap,power=2.5,charts=[0,1,2,3,4,10,11,7])
        Q.append(q)
        x=qmc.Sobol(7,scramble=True,seed=17500+j).random_base2(nr)
        a=remapgg(x,z,gmap).mean(0)
        gg.append(a[:4].sum(0)+np.r_[0,soft]+np.r_[0,0,0,a[4,3]])

    G=np.array(gg)
    H3=float(v20hard.evaluate(str(z))[1])
    if H4 is None:H4=matched_four(z,n4,m4)
    ese=None
    if H5_exchange is None:
        e=v20ident.diagnostics(z,v20ident.DEFAULT,[9235+j for j in range(count)],min(14,nr))
        H5_exchange=e['total_means'][-1][1]
        ese=e['shift_scatter_over_sqrt_count'][-1][1]
    data=report(z,PA,GF,Sg,Q,G.mean(0),G.std(0,ddof=1)/np.sqrt(count),H3,H4,H5_exchange,ese or 0,n=n+4)
    data['config']=dict(level=level,grid=n,quark_map=pmap,gluon_map=gmap,gg_control=0,smoke_test=level==0)
    if ese is None:
        data['scramble_se']['exchange']=None
        data['scramble_se']['combined']=None
    return data if verbose else data['FFA']

def release_point(z):
    key=str(float(z))
    main='v20mixqmc'+(''if z==.5 else '_'+key)+'_17_18122'
    ref='v20mixqmc_'+('16_3418'if z==.5 else key+'_16_3424')
    H4file='v20virt_psummary'if z==.5 else f'v20mixH4_{z}_10_5'
    G=read('v20mixgg')['points'][key]
    H=read(H4file)
    if z==.5:
        hchg=H['grid']['sum_cell_changes'][-1][1]
        hedge=H['face_grid']['sum_cell_changes'][-1][1]
    else:
        refH=read(f'v20mixH4_{z}_8_4')
        hchg=float(abs(array(H['cells'])-array(refH['cells'])).sum(0)[1])
        hedge=H['last_face_delta'][1]
    h4=H['H4'][1]
    identifier='v20ident_'+{.25:'quarter',.5:'half',.75:'threequarter'}[z]
    I=read(identifier)
    H3=float(read('v20hard')['points'][key]['total'][1])
    GA=read('v20mixfour_'+key+'_24')['parts']
    GF=read('v20purefour')['points'][key]['estimates'][-1]['series']
    Sg=read(f'v20mixinsert_ordered_{z}_24')['series']
    Q=read(main)
    out=report(z,GA,GF,Sg,Q['replicas'],G['mean'],[0,0,0,G['stderr'][-1]],H3,h4,
               I['total_means'][-1][1],I['shift_scatter_over_sqrt_count'][-1][1],n=30)
    mean=lambda name:array(read(name)['replicas']).sum((1,2))
    alt=mean(ref)
    q=mean(main)
    rawg=G['combined_direct']
    delta_alt=alt.mean(0)-q.mean(0)
    delta_raw=np.r_[0,array(rawg['mean'])-array(G['mean'])]
    rawse=np.r_[0,array(rawg['stderr'])]
    ppse1=alt.std(0,ddof=1)/np.sqrt(len(alt))
    ppse2=q.std(0,ddof=1)/np.sqrt(len(q))

    base=np.r_[out['nu_residual'],out['H5_3g']]
    out['stability']=dict(P_reference=ref,P_reference_se=ppse1.tolist(),P_reference_minus_primary=delta_alt.tolist(),
              GG_direct_minus_control=delta_raw.tolist(),GG_direct_se=rawse.tolist(),
              no_pole_control=(base+delta_raw).tolist(),no_pole_control_se=np.hypot(rawse,ppse2).tolist(),
              no_pole_control_ref_P=(base+delta_raw+delta_alt).tolist(),
              no_pole_control_ref_P_se=np.hypot(rawse,ppse1).tolist(),
              H4_last_cell_changes=hchg,H4_last_face_change=hedge,
              Sg_20_to_24=(array(Sg)-array(read(f'v20mixinsert_ordered_{z}_20')['series'])).tolist(),
              exchange_last_change=I['total_means'][-1][1]-I['total_means'][-2][1])
    out['sources']=dict(Q=main,GG='v20mixgg',identity=identifier,GA=f'v20mixfour_{z}_24',GF='v20purefour',
                        Sg=f'v20mixinsert_ordered_{z}_24',H3='v20hard',H4=H4file,tri='v20mixtri')
    refB=next(v['result']for v in read('v20np5b_table')['points']if v['z']==z and v['color']=='FFA')
    out['H5_np5b']=dict(value=refB['H5'],scramble_se=refB['scramble_se'],difference=out['H5']-refB['H5'])
    return out
def release():
    points={}
    for z in [.25,.5,.75]:
        d=release_point(z);points[str(z)]=d
        print(z,d['H3'],d['H4'],d['H5_3g'],d['H5_exchange'],d['FFA'],d['scramble_se']['combined'],
              d['stability']['no_pole_control'],flush=True)
    return emit('v20mix_three',points)
if __name__=='__main__':
    import sys
    (release if '--release'in sys.argv else pilot)()
