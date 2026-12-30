"""Fast tests of exact projectors, recurrences, saved cross-checks and coverage."""
from v4r_summary import load,merge
from v4r_project import project,serial
from v4r_more import extra
from v4r_all import exact_more,ctx,acb
from v4r_eval import exact
from mi3_reduce import getpole
import json
def test_v4r():
    early=load('v4r_angles.json')['pairs']
    late=load('v4r_more.json')['pairs']
    assert len(early)==20 and len(late)==22
    for k in ['0_6','5_8']:
        i,j=map(int,k.split('_'))
        assert json.loads(json.dumps(serial(project(i,j,i==5)),default=int))==early[k]
    for k in ['2_6','3_9','0_3']:
        i,j=map(int,k.split('_'))
        assert json.loads(json.dumps(serial(extra(i,j,i==2)),default=int))==late[k]
    for rows in early.values():
        for t in rows:assert getpole([t])+(t[0][3]<=-2)<=3
    for rows in late.values():
        for t in rows:assert getpole([t])+(t[0][3]<=-2)+(t[0][-1]=='L-2')<=3
    with ctx.workdps(55):
        e=acb('-2.000000000001')
        ref=load('mi3_extra_check.json')[4]['ref']
        v=exact_more(e,['.5'],terms=200,N=210)
        u=exact(e,['.5'],terms=200)
        assert abs(v['2_5'][0]/acb(ref['PPa_A3_B3'])+1)<1e-9
        for j in range(1,4):
            assert abs(v[f'2_{12+j}'][0]/acb(ref[f'PPa_A3_T{j}'])-1)<1e-9
            assert abs(u[f'5_{12+j}'][0]/acb(ref[f'PPa_B3_T{j}'])+1)<1e-9
    from v4r_ab import proj
    assert json.loads(json.dumps(serial(proj()),default=int))==load('v4r_ab.json')['pairs']['0_5']
    assert max(load('v4r_ab_check.json')['energy_relative'])<1e-11
    assert max(v['relative'] for v in load('v4r_ab_check.json')['angular'])<1e-11
    assert load('v4r_pp_ab.json')['max_change']<1e-19
    assert load('v4r_summary.json')==json.loads(json.dumps(merge(),default=str))
    for name in ('v4r_pp','v4r_pp_more'):
        assert load(name+'.json')['max_change']<1e-19
    for name in ('v4r_check','v4r_more_check'):
        data=load(name+'.json')
        assert max(v['max_relative'] for v in data['energy'])<1e-11
        for v in data['angular']:
            assert (max(v['scaled_errors'].values()) if 'scaled_errors' in v else v['max_change'])<1e-11
    from v4r_sector import residual,coeff
    from v4r_series import sector,layers,F
    tab=load('v4r_sector.json')['pairs']
    assert set(residual())==set(map(tuple,load('v4r_summary.json')['remaining']))
    assert len(tab)==26 and sum(len(q['rows']) for q in tab.values())==9295
    for i,j in [(1,6),(1,4)]:
        assert tab[f'{i}_{j}']==json.loads(json.dumps(coeff(i,j),default=int))
    assert sum(len(p) for v in load('v4r_fan.json')['fans'].values() for p in v)==1052
    assert sum(s['count'] for t in load('v4r_orders.json').values() for s in t)==2732744
    p=load('v4r_pole.json')
    assert sum(p['candidates'].values())==156 and not p['nonzero']
    assert all(max(t['error'].values())<1e-11 for t in load('v4r_sector_check.json'))
    assert load('v4r_map_check.json')['max_relative']<1e-11
    _,p=layers(sector('1_6',0,0,0,0,F(15,4),F(1,2)),3)
    assert list(map(str,p))==load('v4r_map_check.json')['rational_partial_sums']
    print('CDR PP: 43 Laurent pairs, 7 overlaps, 26 meromorphic sectors, 156 fifth-order residues OK')
if __name__=='__main__':test_v4r()
