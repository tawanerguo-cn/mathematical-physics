"""Retain both accepted projections and the original rejected two-circle comparison.

For the 30/170/341 block retry z=.01 only. Compare against the former high
circle, changing all three contour parameters. Recheck the archived midpoint.
"""
from v20rrsum_eval import prepare,circle,delta,archive_rows
from v20rrsum import D,localcontext,get,save,limit,results
import copy

def run():
    name='rb7_cross'
    tag='v20rrsum_eval_'+name
    current=get(tag)
    if 'additional_circle'in current:return
    key='0.01'
    failed=[(k,z)for k,row in current['circle_shifts'].items()for z,v in row.items()if D(v)>=limit]
    if not failed:return
    assert set(z for k,z in failed)=={key}
    ids=sorted(map(int,current['by_id']))
    assert ids==[30,170,341]
    keep=results/'v20rrsum_first_cross.json'
    if not keep.exists():save('_first_cross',current)
    else:assert get('v20rrsum_first_cross')==current
    reference=archive_rows(get('v20'+name))
    calc=prepare(name,ids)
    setting=[12,'.004',220]
    high=circle(calc,[key,'0.5'],setting,True,True)
    with localcontext()as ctx:
        ctx.prec=48
        updated=copy.deepcopy(current)
        selected={}
        for k,z in failed:
            diff=delta(high[k][z],current['by_id'][k][z])
            anchor=delta(high[k]['0.5'],reference[k]['0.5'])
            assert max(diff,anchor)<limit,(k,diff,anchor)
            print(k,'prior fine vs new',diff,'anchor',anchor,flush=True)
            selected[k]=str(anchor)
            updated['by_id'][k][z]=high[k][z]
            updated['circle_shifts'][k][z]=str(diff)
        updated['additional_circle']=dict(points=[key],settings=setting,archive_shifts=selected,
            reference='v20rrsum_first_cross.json (the former fine circle)',source_ids=ids)
        save('_eval_'+name,updated)
if __name__=='__main__':run()

