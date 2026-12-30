"""Reassemble the completed angular integrations and internal cross-checks."""
from pathlib import Path
import json,csv
from v20ab_build import ROOT
from v20ab_grid import gauss
import numpy as np
def data(stem):
    return json.loads((ROOT/'results'/('v20ab_'+stem+'.json')).read_text(encoding='utf-8'))
def run():
    with open(ROOT/'results/EEC_CF2Tnf_points.csv',encoding='utf-8') as f:
        old={float(r['z']):r for r in csv.DictReader(f)}
    pp=data('pp_quad')
    ps=data('ps_quad')
    assert pp['u']==ps['u']==.075
    check=[]
    for row,z,v0,se,v in zip(pp['rows'],ps['z'],ps['PS_GS_old'],ps['old_se'],ps['runs'][-1]['PS_GS']):
        assert row['z']==z
        q=row['grid'][-1]
        check.append(dict(z=z,pp=q['density'][2],pp_removed_pole=q['density'][3],
            pp_pull=q['pull'],ps=v,ps_pull=(v-v0)/se))
    levels=[{r['z']:r for r in data('full_'+t)} for t in ('L0_20','L1_32','L2_44q')]
    lines=[]
    for z in sorted(old):
        l,h=levels[0][z],levels[1][z]
        q=levels[2].get(z)
        rr=old[z]
        raw=float(rr['CF2Tnf_estimate'])
        mc=float(rr['mc_se'])
        val=h['full_with_v2_others']
        row=dict(z=z,R_L0=l['R'],R_L1=h['R'],R_L2=q['R'] if q else None,
            grid_L1_L0=h['R']-l['R'],grid_L2_L1=q['R']-h['R'] if q else None,
            pre_R_v2=h['old_subtotal'],pre_R_v2_se=h['old_subtotal_se'],
            FFf_L1_plus_v2=val,SU3_nf5=val*40/9,v2=raw,v2_se=mc,pull=(val-raw)/mc,
            mirror_pull=(val-float(rr['mirror_estimate']))/float(rr['mirror_mc_se']) if rr['mirror_estimate'] else None,
            C_total=None)
        lines.append(row)
        print('%.3g %.9g %.9g %+.4g %s %+.3g'%(z,h['R'],val,row['grid_L1_L0'],
            '-' if q is None else ('%+.4g'%row['grid_L2_L1']),row['pull']))
    out=dict(convention='a^3 CF^2 Tf nf removed, Born, mu=Q, dz, open angle',
             caveat='Only R uses the new full-mass quadrature here. Other terms use v2 incl. stochastic H and SS. Pulls test v2 MC scatter only and the angular checks share amplitudes.',
             fixed_u=.075,fixed_u_angular_tests=check,open=lines,C_total=None)
    (ROOT/'results/v20ab_table.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    with open(ROOT/'results/v20ab_table.csv','w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(lines[0]))
        w.writeheader()
        w.writerows(lines)
if __name__=='__main__':run()
