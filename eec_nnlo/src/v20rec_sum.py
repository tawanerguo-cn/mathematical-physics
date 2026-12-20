"""Combine the disjoint connected masks only. Preserve v18 checks separately."""
from decimal import Decimal,localcontext
import json
from v20rec import read,groups,results,colors
from v20rec_kernel import angles

def combine(names):
    entries=[json.loads((results/f'v20rec_{name}.json').read_text(encoding='utf-8')) for name in names]
    ids=sorted(i for entry in entries for i in entry['indices'])
    assert len(ids)==len(set(ids))
    assert all(e['additive'] and e['powers']==list(range(-6,1))for e in entries)
    rows=read(ids)
    values={}
    with localcontext() as ctx:
        ctx.prec=40
        for z in angles:
            values[z]={}
            for c in colors:
                if any(c in entry['values'][z]for entry in entries):
                    values[z][c]=[str(sum(Decimal(entry['values'][z][c][j])for entry in entries if c in entry['values'][z]))for j in range(7)]
    data=dict(scope='Connected raw RR subtable, masks contain 28. Born, b=-epsilon. No disconnected terms.',
        families=len(ids),indices=ids,masks={i:list(rows[i][0]) for i in ids},records=sum(len(v[-1])for v in rows.values()),
        parts={e['scope']:e['indices']for e in entries},powers=list(range(-6,1)),values=values,
        max_family_circle_difference=max(max(e['scaled_by_family'].values())for e in entries))
    (results/'v20rec_answer.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
    print(len(ids),data['records'],data['max_family_circle_difference'])
if __name__=='__main__':combine([k for k in groups if k!='already_in_v18'])
