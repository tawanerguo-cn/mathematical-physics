"""Summarize the fully deterministic open-angle FFf calculation."""
from v20ab_build import ROOT
from v20ab_table import data
import json,csv

def run():
    old=data('table')
    out=[]
    comparisons={v['z']:v for v in old['open']}
    levels=[]
    for k in ['L0_20','L1_32','L2_44q']:
        levels.append({r['z']:r for r in data('join_'+k)})
    for z in sorted(comparisons):
        t=comparisons[z]
        q=levels[2].get(z)
        l=levels[0][z]
        v=levels[1][z]
        a=v['full']
        item=dict(z=z,VVX_Born_local=v['base'],R=v['R'],H_PP_PS=v['H'],RR_SS=v['RR_SS'],H_SS=v['H_SS'],
                  FFf_L1=a,weighted_Nc3_nf5=a*40/9,FFf_L0=l['full'],FFf_L2=q['full'] if q else None,
                  L1_minus_L0=a-l['full'],L2_minus_L1=q['full']-a if q else None,
                  v2_MC=t['v2'],v2_MC_se=t['v2_se'],delta_v2=a-t['v2'],delta_over_v2_se=(a-t['v2'])/t['v2_se'],
                  delta_vs_v2_nonR=v['diff_vs_old_others'],
                  R_L2=q['R'] if q else None,H_L2=q['H'] if q else None,
                  RR_SS_L2=q['RR_SS'] if q else None,H_SS_L2=q['H_SS'] if q else None,
                  weighted_L2=q['full']*40/9 if q else None,
                  delta_L2_over_v2_se=(q['full']-t['v2'])/t['v2_se'] if q else None,C_total=None)
        out.append(item)
        print(z,*(f'{x:.8g}' if x is not None else '-' for x in (a,item['L1_minus_L0'],item['L2_minus_L1'],item['delta_over_v2_se'])))
    with (ROOT/'results/v20ab_open.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    meta=dict(convention='a^3 CF^2 Tf nf stripped, sigma0 normalization, mu=Q, dz, open angle',
      status='All cuts, deterministic estimates from reduced finite integrals. Grid variation and v2 MC discrepancy are not error bounds. C_total not computed.',
      weights='Nc=3,nf=5 multiplies FFf by 40/9. Each distinct unordered pair already includes both orderings.',
      values=out)
    (ROOT/'results/v20ab_open.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':run()
