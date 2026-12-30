"""Assemble raw FFF at fixed open angles; no interpolation or pole correction."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure import ROOT,DST,NINE,ANGLES,get,put,name,np,json,sys,pure,four,soft,stage
from math import fsum,hypot,factorial

def totals(z,h3,h4,real,exchange):
    val=fsum([h3,h4,real,exchange])
    return dict(z=z,H3=h3,H4=h4,H5_3g=real,H5_exchange=exchange,
                H5=real+exchange,total=val)

def archived(z):
    d=get('v20pure_three.json')['points'][str(z)]
    a=d['stability']
    data=totals(z,d['H3'],d['H4'],d['H5_3g'],d['H5_exchange'])
    assert abs(data['total']-d['FFF'])<2e-10
    data['total']=d['FFF']
    data['source']='v20pure_three.json'
    sig=hypot(a['gg_scramble_se'],a['exchange_scramble_se'])
    changes=dict(H4=a['H4'],interior=a['interior']['last_absolute_change_sum'],
                 faces=a['endpoints']['last_absolute_change_sum'])
    data['diagnostic']=dict(grid_changes_abs=changes,grid_change_l1=fsum(changes.values()),GG_stderr=a['gg_scramble_se'],
          exchange_stderr=a['exchange_scramble_se'],exchange_change=a['exchange_last_change'],
          random_stderr=sig,nu_residual=d['nu_residual'],Mellin_shift_12=d['crosscheck']['12']-d['H5_3g'],
          warning='Archived unshifted result. Original interior, face and H4 changes are retained. GF grid variation was not included in the old diagnostic.')
    data['reliability']='沿用原三点的直接有限部和原网格诊断。四体反项 G 的变化未计入该档网格差。'
    return data
def listlevels(z,tag):
    q=[get(f.name)for f in DST.glob(f'v20ninepure_{z}_{tag}_*.json')]
    return sorted(q,key=lambda d:tuple(d['settings']))
def realrow(d):
    r=np.array(d['H5_no_exchange'])
    gg=d['real']['GG'][-1]-d['gg_soft'][-1]
    coeff=d['subtraction']['sum'][-1]+d['gg_soft'][-1]
    t=fsum([gg,coeff,*d['interior'],*d['endpoints']])
    assert abs(t-r[-1])<1e-6
    row=dict(source=name(d['z'],d['tag']),settings=d['settings'],lattice_error=d['lattice_error'],
                interior=d['interior'],faces=d['endpoints'],GG_residual=gg,GF_and_other=coeff,
                H5_3g=float(r[-1]),GG_stderr=d['gg_se'][-1],nu_residual=r[:-1].tolist(),
                Mellin_shift_12=d['crosscheck']['12']-r[-1])
    if 'replaced'in d:
        row['support']={k:d[k]for k in ['replaced','angular_interior','angular_faces','warp','scale']}
    if 'gg_profile'in d:row['gg_profile']=d['gg_profile']
    return row
def alternatives(z):
    # Update only complete alternate rolls used for the production figure.
    tags=ALT.get(z,())
    return [realrow(get(name(z,label))) for label in tags if (DST/name(z,label)).exists()]
ALT={.01:('alt_2_1_-1_11-10-16_25-24-27','alt_2_1_-1_11-10-16_30-29-32'),
     .95:('alt_2_1_-1_11-10-16_23-23-26_i2-3-4-7-9-10-11',),
     .99:('alt_2_1_-1_11-10-16_23-23-26','alt_2_1_-1_11-10-16_28-27-31')}
GGLOG={.9:(19,8,552871),.99:(19,8,552871),.95:(19,8,671903)}
def readygg(z):
    return z in GGLOG and (DST/name(z,'gglogset_'+'_'.join(map(str,GGLOG[z])))).exists()
def replace_gg(z,row,gg):
    g=get(name(z,'gglogset_'+'_'.join(map(str,gg))))
    def compute():
        a=get(row['source'])
        r=a['real'].copy()
        r['GG']=[0,*(np.array(g['estimate'])+a['gg_soft']).tolist()]
        a.update(pure.merge(z,np.array(a['gf']),r),gg_profile=name(z,g['tag']),gg_se=g['stderr'][-1],
                 parent_grid=row['source'])
        err=a['H5_no_exchange']
        a['crosscheck']={str(k):fsum(err[-j-1]*k**j/factorial(j)for j in range(5))for k in [0,3,6,9,12]}
        return a
    label=get(row['source'])['tag']
    return realrow(stage(z,'profile_'+g['tag']+'_'+label,compute))
def erow(d):
    return dict(source=name(d['z'],d['tag']),settings=d['settings'],
                total=d['total_means'][-1][0],stderr=d['shift_scatter_over_sqrt_count'][-1][0],
                nested=d['last_increment'][0],largest_node=d['peak'][0])
def h4row(z):
    h=get('v20nine_pair.json')['h4'][str(z)]
    available=sorted([q for q in h['grids'].values()if 'bulk'in q],key=lambda q:(q['n'],q['m']))
    grids=[dict(n=u['n'],m=u['m'],H4=u['H4'][0],bulk=np.array(u['bulk'])[:,0].tolist(),
                map=u.get('map'),source='v20nine_pair.json')for u in available]
    h4=h['H4'][0]
    assert abs(h4-grids[-1]['H4'])<1e-7
    face_change=h['face_change_sum'][0]
    private={}
    for f in DST.glob(f'v20ninepure_{z}_map4bulk_*.json'):
        v=get(f.name)
        k=(v['n'],v['m'])
        private.setdefault(k,{})[v['part']]=(f.name,v['bulk'])
    for (n,m),rows in sorted(private.items()):
        if len(rows)!=6:continue
        sources,b=zip(*(rows[i]for i in range(6)))
        edges=sorted(h['faces'].values(),key=lambda v:v['n'])
        add=np.array(edges[-1]['values'])[:,0]
        if edges[-1]['n']<44:
            new=np.array(get(name(z,'f4_44_24'))['edges'])
            face_change=float(abs(new-add).sum())
            add=new
        ct=np.array(h['ct'])[:,0]
        h4=float((np.array(b)+add).sum()-ct.sum())
        grids.append(dict(n=n,m=m,H4=h4,bulk=b,map=4,source=list(sources)))
    unique={}
    repeats=[]
    for g in grids:
        key=g['n'],g['m']
        if key in unique:
            prev=unique[key]
            repeats.append(dict(n=g['n'],m=g['m'],delta=g['H4']-prev['H4'],
                                first_source=prev['source'],second_source=g['source']))
        unique[key]=g
    grids=[unique[k]for k in sorted(unique)]
    h4=grids[-1]['H4']
    def delta():return np.array(grids[-1]['bulk'])-grids[-2]['bulk']
    edges=sorted(h['faces'].values(),key=lambda v:v['n'])
    facelevels=[dict(n=v['n'],m=v['m'],symmetric=v.get('symmetric',False),values=np.array(v['values'])[:,0].tolist())for v in edges]
    if private and edges[-1]['n']<44 and (DST/name(z,'f4_44_24')).exists():
        facelevels.append(dict(n=44,m=24,symmetric=False,values=get(name(z,'f4_44_24'))['edges']))
    return dict(source='v20nine_pair.json',selected=h4,grids=grids,face_levels=facelevels,same_grid_checks=repeats,
                ct=np.array(h['ct'])[:,0].tolist(),
                bulk_change_abs=float(abs(delta()).sum())if len(grids)>1 else None,
                face_change_abs=face_change)
def side(z):
    key=str(z)
    hard=float(get('v20hard.json')['points'][key]['total'][0])
    h4=h4row(z)
    primary=[realrow(q)for q in listlevels(z,'real')]
    real=primary+alternatives(z)
    exch=[erow(q)for q in listlevels(z,'x_140')]
    before=real[-1]
    if readygg(z):
        real.append(replace_gg(z,before,GGLOG[z]))
    hi=real[-1];ex=exch[-1]
    d=totals(z,hard,h4['selected'],hi['H5_3g'],ex['total'])
    d.update(real_levels=real,exchange_levels=exch,H4_levels=h4)
    if readygg(z):
        g=get(hi['gg_profile'])
        seeds=g['seeds']
        sample=np.array(g['local'])[:,-1,-1]
    else:
        power,count,seed=primary[-1]['settings'][7:]
        seeds=list(range(seed,seed+count))
        sample=np.array([sum(v[-1]for v in get(name(z,f'gg_{power}_{j}'))['rows'])for j in seeds])
    assert abs(float(np.mean(sample))-hi['GG_residual'])<1.e-7
    d['GG_replicas']=dict(seeds=seeds,values=sample.tolist())
    sig=hypot(hi['GG_stderr'],ex['stderr'])
    a=dict(random_stderr=sig,GG_stderr=hi['GG_stderr'],exchange_stderr=ex['stderr'],
           nu_residual=hi['nu_residual'],Mellin_shift_12=hi['Mellin_shift_12'])
    changes=dict(H4_bulk=h4['bulk_change_abs'],H4_face=h4['face_change_abs'])
    if len(real)>1:
        lo=real[-3]if readygg(z)else real[-2]
        a['H5_3g_change']=hi['H5_3g']-lo['H5_3g']
        for k in ('interior','faces'):
            # A profile may re-use an earlier chart. Compare each chart
            # with the most recent preceding different value.
            delta=[x-next((old[k][i]for old in reversed(real[:-1])if old[k][i]!=x),x)
                   for i,x in enumerate(hi[k])]
            v=np.array(delta)
            changes[k]=float(abs(v).sum())
            a[k+'_change']=float(v.sum())
            a[k+'_deltas']=delta
        if len(primary)>1:
            changes['GF']=abs(primary[-1]['GF_and_other']-primary[-2]['GF_and_other'])
            a['GG_residual_change']=primary[-1]['GG_residual']-primary[-2]['GG_residual']
        if 'support'in before:
            a.update(primary_H5=primary[-1]['H5_3g'],support_change_from_primary=before['H5_3g']-primary[-1]['H5_3g'],
                     primary_shift=primary[-1]['Mellin_shift_12'])
        if readygg(z):
            a.update(GG_uniform_to_log_change=hi['GG_residual']-before['GG_residual'],GG_uniform_stderr=before['GG_stderr'])
    if len(exch)>1:
        a['exchange_change']=ex['total']-exch[-2]['total']
    a['grid_changes_abs']=changes
    if len(real)>1 and len(exch)>1 and len(h4['grids'])>1:
        ref=fsum([hard,h4['grids'][-2]['H4'],lo['H5_3g'],exch[-2]['total']])
        a.update(lower_total=ref,total_change=d['total']-ref)
    else:
        a['warning']='At least one component has only a single completed resolution.'
    a['grid_change_l1']=fsum(v for v in changes.values()if v is not None)
    audit=get('v20ninepure_quad_check.json')[key][-1]
    a.update(exchange_peak_in_mean=audit['max_single_fff_node_in_mean'],
             exchange_binary128_tail_change=audit['peak_fff_difference_l1'],
             exchange_binary128_rescued=audit['nonfinite_in_ld'])
    d['reliability']={
        .01:'小角端三胶子的 PG 高区面及同味交换均敏感。另用固定圆弧支集和径向重参数化核对。补偿前的交换样本未能稳定判定该分量的符号。',
        .05:'三胶子积分的面和同味交换是主要变化来源。保留独立扰动及三档直接计算的差。',
        .1:'不同径向和四体网格的总量相近。同味交换对少数大样本仍敏感。',
        .9:'四体最后两档同时改变了网格和坐标。同一高档网格另以单色核交叉核对。GG 采用相同扰动与 0.99 配对。',
        .95:'PP、PG 面和内部的正负变化会互相抵消。同味交换有重尾，不能只用总量变化估计误差。',
        .99:'最敏感的角点。PP、PG 与反项间有大数相消。四体结果随方位阶数改变，补偿前的交换项符号也未被数值稳定判定。'}[z]
    a['detail']='Grid L1 sums absolute changes of individual cells, each compared with its most recent distinct grid. The signed total change uses the preceding completed profiles, including any reused cells.'
    d['diagnostic']=a
    return d
def apply_exchange(out,correction):
    assert correction['angles']==list(NINE)
    assert correction['colors']==['FFF','FFA','FAA']
    cov=np.array(correction['covariance'])[::3,::3]
    out['exchange_source']='v20cmex_nine.json'
    out['exchange_shift_source']=correction['source']
    out['exchange_order']=list(NINE)
    out['exchange_covariance']=cov.tolist()
    for j,z in enumerate(NINE):
        k=str(z)
        x=correction['points'][k]
        r=out['points'][k]
        a=r['diagnostic']
        assert abs(r['H5_exchange']-x['old'][0])<1.e-8
        assert abs(a['exchange_stderr']-x['old_stderr'][0])<1.e-8
        assert abs(x['old'][0]+x['shift'][0]-x['total'][0])<1.e-8
        assert abs(cov[j,j]**.5-x['stderr'][0])<1.e-8
        r['before_exchange_shift']={key:r[key]for key in ('H5_exchange','H5','total')}
        r['exchange_shift']=x['shift'][0]
        r['exchange_shift_source']=correction['source']
        r.update(totals(z,r['H3'],r['H4'],r['H5_3g'],x['total'][0]))
        a.update(exchange_old_stderr=x['old_stderr'][0],exchange_shift_stderr=x['shift_stderr'][0],
                 exchange_shift_change=x['shift_last_change'][0],exchange_old_change=a['exchange_change'],
                 exchange_stderr=x['stderr'][0],random_stderr=hypot(x['stderr'][0],a['GG_stderr']))
        a['exchange_change']+=a['exchange_shift_change']
        if 'lower_total'in a:
            a['lower_total']+=r['exchange_shift']-a['exchange_shift_change']
            a['total_change']=r['total']-a['lower_total']
        if z not in ANGLES:
            a['warning']='Archived three-gluon, H3 and H4 terms plus corrected exchange. GF grid variation was not included in the original diagnostic.'
            r['reliability']='三胶子和三、四体沿用原三点的直接计算。四体反项 G 的变化未计入旧网格差。同味交换已加独立的角流边界补偿。'
        print('corrected',k,r['total'],'shift',r['exchange_shift'],'SE',a['random_stderr'])
    out['exchange_corrected']=True
def report(final=False):
    out=dict(format=1,color='FFF',normalization='Born-normalized dz coefficient of (alpha_s(Q)/(2*pi))^3 C_F^3. Open interval only.',
             note='No interpolation or fitted or Mellin-pole correction. Random standard errors describe scrambled means only. Grid changes, auxiliary Mellin residuals and tails are separate diagnostics, not confidence intervals or rigorous bounds.',
             hard='v20hard.json',powers=[-4,-3,-2,-1,0],points={})
    for z in NINE:
        try:r=side(z)if z in ANGLES else archived(z)
        except (KeyError,IndexError,FileNotFoundError):
            if final or z not in ANGLES:raise
            continue
        out['points'][str(z)]=r
        a=r['diagnostic']
        print(z,round(r['total'],6),'stat',round(a['random_stderr'],3),'last change',a.get('total_change'),
              'cells',a['grid_changes_abs'],'log shift',round(a['Mellin_shift_12'],4),flush=True)
    out['complete']=len(out['points'])==9
    blocks={}
    for z,q in out['points'].items():
        if 'GG_replicas'in q:
            row=q['GG_replicas']
            blocks.setdefault(tuple(row['seeds']),{})[z]=row['values']
    out['GG_covariance']=[]
    for seq,values in blocks.items():
        a=np.atleast_2d(np.cov(list(values.values()),ddof=1))/len(seq)
        out['GG_covariance'].append(dict(seeds=seq,angles=list(values),covariance_of_mean=a.tolist()))
    out['exchange_corrected']=False
    if out['complete']and (DST/'v20cmex_nine.json').exists():
        apply_exchange(out,get('v20cmex_nine.json'))
    if final:
        assert out['exchange_corrected']
        assert all(readygg(z)for z in GGLOG)
        assert all(len(alternatives(z))==len(tags)for z,tags in ALT.items())
        assert out['complete']and all('total_change'in out['points'][str(z)]['diagnostic']for z in ANGLES)
    put('v20nine_FFF.json'if final else'v20ninepure_progress.json',out)
    return out
if __name__=='__main__':report('--final'in sys.argv)
