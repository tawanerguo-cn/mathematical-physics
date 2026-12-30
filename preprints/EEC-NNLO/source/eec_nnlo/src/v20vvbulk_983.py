"""Disjoint join of the first 945 rows with the new 38 rows, with explicit truncations."""
from v20vvbulk_run import read,colors,root
from collections import Counter
import numpy as np
import json

def joined():
    raw=read('v20vvbulk_partition')['rows']
    finished=[];remaining=[]
    for g,entries in raw.items():
        for entry in entries:
            src,i,c,k=entry
            if g=='three_missing' or (g.endswith('_missing')and(c=='FFf'or(c=='FAf'and k in ([1,1,2],[2,1,1])))):
                finished.append(entry)
            elif g.endswith('_missing'):remaining.append(entry)
    assert len(finished)==38 and len(remaining)==684
    assert len({(s,i)for s,i,*_ in finished+remaining})==722
    unresolved=Counter(c for s,i,c,k in remaining)
    assert not {'FFf','Fff'}.intersection(unresolved)
    tri=read('v20vvbulk_cube_angles')['points'];box=read('v20vvbulk_box_angles')['points']
    prior=read('v20vvbulk_partial')['points']
    midpoint=root/'results/v20vvbulk_box_refine.json'
    if midpoint.exists():box['0.5']=read('v20vvbulk_box_refine')['details']
    out=dict(scope='Bare raw open-angle RV only. Graph coverage is complete for FFf and Fff. No four-body coupling counterterm. Large finite-order changes.',
             rows=983,pairs=5898,missing_pairs=4104,colors=[*colors,'S'],powers=list(range(-6,1)),
             remaining_rows_by_color=dict(unresolved),additional_rows=finished,points={})
    for z in ('0.25','0.5','0.75'):
        res=np.zeros((7,7));res[:6]=prior[z]['partial_945']
        v=tri[z];b=box[z]
        res[:2,2:]+=np.array(v['high'])
        res[3,2:]+=np.array(b['box_high'])
        res[4,2:]+=np.array(b['FAf_same_box'])
        assert np.array_equal(res[3],b['FFf_sum'])
        out['points'][z]=dict(three_mass_order=4,box_order=4 if z=='0.5'and midpoint.exists()else 3,
               partial_983=res.tolist(),shift_three_mass=v['change'],shift_FFf_box=b['box_change'])
    return out
if __name__=='__main__':
    out=joined()
    (root/'results/v20vvbulk_partial_983.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out['remaining_rows_by_color'])
