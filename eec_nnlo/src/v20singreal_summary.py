"""Join the deterministic C-sphere projections with existing non-real blocks.
The independent randomised five-body estimates enter only the comparisons.
"""
from pathlib import Path
from collections import defaultdict
import math,json
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
def read(name):return json.loads((RES/name).read_text(encoding='utf8'))
def summarize():
    refs={x['z']:dict(x,nonreal_source='v20nine_S.json')for x in read('v20nine_S.json')['S']}
    refs[.37]=dict(read('v20sing_total.json')['points']['0.37']['high'],nonreal_source='v20sing_total.json')
    groups=defaultdict(list);diagnostic=[]
    for suffix in ['05','side','edge','edge_map','rest']:
        name='v20singreal_'+suffix+'.json'
        for q in read(name):
            z=q['z'];row=dict(q,file=name)
            if z>=.95 and 'edge' not in row:diagnostic.append(row)
            else:groups[z].append(row)
    assert set(refs)==set(groups)
    records=[]
    for z,rows in sorted(groups.items()):
        rows=sorted(rows,key=lambda x:x['orders'][0])
        assert [x['orders'][0]for x in rows]==([4,6,8]if z==.5 else[4,6])
        for r in rows:
            assert abs(sum(r[k]for k in ['same','cross','qg'])-r['total'])<1.e-14
            assert r['projected']==6*r['orders'][0]**5
        ref=refs[z];base=ref['nonreal'];se=ref['rr_sampling_se']
        high=rows[-1];rr=high['total']
        old=ref['total']-base;new=math.fsum([base,rr])
        records.append(dict(z=z,total=new,S=new,RR=rr,SU3_nf5=40*new/99,
                          nonreal=base,nonreal_source=ref['nonreal_source'],
                          change_vs_previous=rr-rows[-2]['total'],levels=rows,
                          random_RR_reference=old,random_RR_se=se,
                          difference=rr-old,difference_over_reference_se=(rr-old)/se))
    report=dict(normalization='Born dz, stripped of a^3 kappa. SU3_nf5 multiplies by 40/99.',
        method='C sphere eliminated in closed elementary form. Remaining five deterministic polynomial moments. No random RR term enters S.',
        scope='Level changes and comparison discrepancies are empirical. Neither the interpolation residual nor the reference random standard error bounds S.',
        convention='Use the sinh and cosine chart for z >= 0.95. The extra z=0.37 is kept alongside the original nine.',
        S=records,alternative_edge_with_clipping=diagnostic)
    (RES/'v20singreal_summary.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
    return report
if __name__=='__main__':
    for row in summarize()['S']:
        print(row['z'],*[f'{x["total"]:.8f}'for x in row['levels']],f"{row['total']:.8f}",round(row['difference_over_reference_se'],2))
