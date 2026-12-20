"""Reconstruct the adapted angular quadratures, diagnostics and weighted .99 shift."""
from v20ninepair_base import ROOT,single
if __name__=='__main__':single()
import json
from math import fsum
from copy import deepcopy
import numpy as np
from v20nine import check,refined_faf,dot,NS

def get(tag):
    return json.loads((ROOT/('results/'+tag+'.json')).read_text(encoding='utf8'))

def run():
    z='0.99'
    d=get('v20ninepair_fgrid')
    assert d['colors']==['FFf','FAf','Fff']
    t=d['points'][z]
    a=get('v20nine_pair')['h4'][z]
    b=get('v20nine_FAf')
    old=next(r for r in b['rows']if r['z']==float(z))
    oldh=np.array(a['grids']['10_7']['bulk'])[:,3:]
    assert a['grids']['10_7']['map']==4
    assert a['faces']['64']['symmetric']
    faces=np.array(a['faces']['64']['values'])[:,3:]
    prev=np.array(a['faces']['48']['values'])[:,3:]
    ct=np.array(a['ct'])[:,3:].sum(0)
    np.testing.assert_allclose(t['face_change'],abs(faces-prev).sum(0))
    ref=float(get('v20hardff_raw')['points'][z]['H4'])
    check(t['Fff_reference'],ref)
    check3=lambda x,y:np.testing.assert_allclose(x,y,rtol=2e-11,atol=2e-9)
    for n,m in ((10,7),(12,9),(15,11),(18,13)):
        q=t['grids'][f'{n}_{m}_1.0']
        assert [r['part']for r in q['rows']]==list(range(6))
        for r in q['rows']:
            assert r['nodes']==n**3*2*m
            assert 0<r['checked']<=60 and r['quad']+r['checked']<=r['nodes']
        cells=np.array([r['bulk']for r in q['rows']])
        h=(cells+faces).sum(0)-ct
        check3(h,q['H4'])
        check3(q['l1_vs_six_color'],abs(cells-oldh).sum(0))
        check3(q['diff_vs_six_color'],(cells-oldh).sum(0))
        if n==10:
            assert max(q['l1_vs_six_color'])<.02
        if n==18:
            check3(t['last_cell_change_sum'],abs(cells-previous).sum(0))
            check3(t['last_delta'],(cells-previous).sum(0))
            check3(t['H4'],q['H4'])
        print(n,m,'FAf',h[1],'Fff-reference',h[2]-ref,'quad',sum(r['quad']for r in q['rows']))
        previous=cells
    new,diag=refined_faf(old,t,a)
    check(new,old['total']-old['H4']+h[1])
    shifts=fsum(map(abs,old['H5_changes'].values()))
    check(diag['component_variation'],shifts+t['last_cell_change_sum'][1]+t['face_change'][1]+q['audit_l1'][1])
    check(diag['grid_change'],t['last_delta'][1]+fsum(old['H5_changes'].values()))
    check(diag['diagnostic_scale'],max(abs(diag['grid_change']),old['log_shift_variation'],diag['component_variation']))
    row=get('v20nine')['points'][z]
    check(row['Born']['stripped']['FAf'],new)
    u=row['FAf_H4_update']
    check(u['weighted_change'],10*(h[1]-old['H4']))
    check(u['previous_Born_NS'],dot(dict(row['Born']['stripped'],FAf=old['total']),NS))
    for norm in ('Born','total'):
        for c,f in (('non_singlet','NS'),('EM','EM')):
            check(row[norm][c]-u['weighted_change'],u['previous_'+norm+'_'+f])
    for wrong in ('bulk','z','ordering'):
        v=deepcopy(t)
        sector=v['grids']['18_13_1.0']['rows'][0]
        if wrong=='bulk':sector['bulk'][1]+=1
        elif wrong=='z':v['z']=.9
        else:sector['part']=1
        try:refined_faf(old,v,a)
        except ValueError:continue
        raise AssertionError(('wrong grid accepted',wrong))
    print('verified FAf H4 component and weights',u['weighted_change'])
if __name__=='__main__':run()
