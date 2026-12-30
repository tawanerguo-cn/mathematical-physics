"""Reconstruct selective H4 refinement. Decisions depend only on internal numerical checks."""
from math import fsum
from v20threepoints import check,COLORS,NS

def diagnostics(g,base,sha):
    assert g['base_sha256']==sha and g['base_file']=='v20nine_pair.json'
    assert g['z']==base['z']==.99 and tuple(g['colors'])==COLORS[:6]
    assert g['parts']==[2,3,4]and g['ex']==[1.12,1.03,1.]and g['map']==4
    assert g['base_order']==base['best']==[10,7]
    for a,b in zip(g['base_H4'],base['H4'],strict=True):check(a,b)
    b=base['grids']['10_7']
    low=base['grids']['8_6']
    assert g['face_order']==b['face_order']==64 and b['map']==low['map']==4
    ct=base['ct'];f=base['faces']['64']['values']
    def weight(u):
        return fsum(float(NS[j])*u[j] for j in (1,2))
    keep=[j for j in range(6)if j not in g['parts']]
    unaltered=[fsum(abs(b['bulk'][j][k]-low['bulk'][j][k])for j in keep)for k in range(6)]
    old=b['bulk'];trials=[]
    prior=weight(base['last_cell_change_sum'])
    for key in ('10_10','12_12','14_14','16_16'):
        if key not in g['grids']or 'H4'not in g['grids'][key]:break
        t=g['grids'][key];n,m=map(int,key.split('_'))
        assert (t['n'],t['m'])==(n,m)and [r['part']for r in t['rows']]==g['parts']
        for j in keep:
            if t['bulk'][j]!=b['bulk'][j]:raise ValueError('changed an unrefined cell')
        direct=[0.]*6;precision=[0.]*6;fff=[]
        for r in t['rows']:
            j=r['part']
            assert r['n']==2*m*n**3 and r['cell']==t['bulk'][j]
            if r.get('independent_fff'):fff.append(abs(r['independent_fff']['diff']))
            assert r['direct_probe']['count']>=5
            for k in range(6):
                direct[k]+=r['direct_probe']['weighted_l1'][k]
                precision[k]+=fsum(p['sumabs'][k]for p in r['audit'])
        for k,v in enumerate(t['H4']):
            check(v,fsum(r[k]for r in t['bulk'])+fsum(r[k]for r in f)-fsum(r[k]for r in ct))
            check(t['last_cell_l1'][k],fsum(abs(r[k]-s[k])for r,s in zip(t['bulk'],old,strict=True)))
        gap=weight(t['last_cell_l1'])
        check(gap,t['pair_NS_l1_uncombined'])
        check(t['pair_NS_change_from_base'],weight(t['H4'])-weight(b['H4']))
        trials.append(dict(order=[n,m],H4=t['H4'][:3],last_cell_l1=t['last_cell_l1'][:3],
            weighted_change=t['pair_NS_change_from_base'],weighted_step=t['pair_NS_delta'],weighted_l1=gap,
            direct_check_l1=direct[:3],precision_check_l1=precision[:3],same_grid_abs_FFF=fff))
        old=t['bulk']
    if len(trials)<2:return
    last=trials[-1]
    varied=[a+b for a,b in zip(last['last_cell_l1'],unaltered)]
    common=(len(trials[0]['same_grid_abs_FFF'])==3 and max(trials[0]['same_grid_abs_FFF'])<.01)
    probes=all(weight(q['direct_check_l1'])<.1 and weight(q['precision_check_l1'])<2 for q in trials)
    # Require a step at least three times smaller than the old displacement,
    # with untouched cells included, before replacing the base estimate.
    stable=weight(varied)<prior/3
    return dict(accepted=bool(common and probes and stable),checks=dict(independent_FFF=common,
        direct_and_precision=probes,grid_change=stable),trials=trials,
        base_order=g['base_order'],base_weighted_l1=prior,last_order=last['order'],
        refined_parts=g['parts'],retained_parts=keep,combined_change_l1=varied,
        weighted_l1=weight(varied),weighted_change=last['weighted_change'],
        rule='All three FFF comparisons at 10x10 below .01. Per-grid weighted FFA+FAA direct probe L1 below .1 and precision audit L1 below 2. Mixed-grid step including untouched sector variations below one third of the old 8x6 to 10x7 weighted absolute step.')

def apply(d,selected,allroutes,diag,base):
    """Shift only FFA/FAA in the matched table. Keep all original direct values."""
    if not d or not d['accepted']:return
    for i in (1,2):
        c=COLORS[i]
        if selected[c]in ('v20nine_pair','v20threepoints'):
            raise ValueError('refined H4 requires matching H5 data')
        a=diag[c]
        check(a['H4'],base['H4'][i])
        old=a['H4'];new=d['trials'][-1]['H4'][i];total=fsum((a['H3'],new,a['H5']))
        check(allroutes[c][selected[c]],total+old-new)
        selected[c]+='+v20ninepair_pgrid.H4'
        allroutes[c][selected[c]]=total
        a.update(H4_before_pgrid=old,H4=new,H4_shift=new-old,H4_grid=d['last_order'],
             H4_source='v20ninepair_pgrid:2,3,4 + v20nine_pair:0,1,5',
             H4_cell_change=d['combined_change_l1'][i],H4_face_change=base['face_change_sum'][i])
        if i==2:
            a['H4_absolute_cell_changes']=a['H4_cell_change']
            a['H4_level']=d['last_order']
            if 'total_raw'in a:
                a['total_raw_before_pgrid']=a['total_raw']
                a['total_raw']=fsum((a['H3'],new,a['H5_raw']))
        else:
            a['stability_at_source']=a['stability']
            a['stability']=dict(a['stability'],H4_last_cell_changes=a['H4_cell_change'],
                                H4_last_face_change=a['H4_face_change'])
