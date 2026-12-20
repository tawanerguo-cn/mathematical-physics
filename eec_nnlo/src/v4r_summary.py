"""Disjoint sums of bare PP columns. Decimal strings retain guard digits."""
import json
from pathlib import Path
from decimal import Decimal as D, localcontext
from cdrq5 import weights
ROOT=Path(__file__).resolve().parents[1]
def load(name):return json.loads((ROOT/'results'/name).read_text())
def merge():
    early=load('v4r_pp.json')['points']
    late=load('v4r_pp_more.json')['points']
    ab=load('v4r_pp_ab.json')['points']
    decay=[v for v in load('cdr_decay_pp.json')['points'] if v['label']=='FAf']
    pairs={tuple(map(int,k.split('_'))) for q in [early,late] for k in q if k[0].isdigit()}
    assert len(pairs)==42
    live={(i,j) for i in range(16) for j in range(i,16) if weights(i,j)[1]}
    st={(i,j) for i,j in live if i>=6}
    todo=live-st-pairs-{(0,5)}
    assert len(live)==118 and len(st)==49 and len(todo)==26
    rows=[]
    with localcontext() as c:
        c.prec=35
        for i,z in enumerate((ROOT/'data/nine_z.txt').read_text().split()):
            def seq(row):
                assert row['z']==z
                return list(map(D,row['laurent']))
            def plus(a,b,sign=1):return [x+sign*y for x,y in zip(a,b)]
            v=plus(seq(early['total'][i]),seq(late['total'][i]))
            m=plus(seq(early['overlap_mi3_PPa'][i]),seq(late['overlap_mi3_PPa'][i]))
            full=plus(v,seq(ab[i]))
            rows.append(dict(z=z,all43=full,added36=plus(full,m,-1),all43_including_decay55=plus(full,seq(decay[i])),all42=v,mi3_7=m,added35=plus(v,m,-1),including_decay55=plus(v,seq(decay[i])),decay_change=decay[i]['change']))
    return dict(note='Bare CDR PP FAf only. Includes both ordered 12 and 21. No subtraction. Change of decay55 applies to that input separately. Precision of including_decay55 limited by it.',powers=[-3,-2,-1,0],
        indices='zero-based cdrq5.DIA',pairs=sorted(pairs|{(0,5)}),remaining=sorted(todo),points=rows)
if __name__=='__main__':
    out=merge()
    print(out['points'][4])
    (ROOT/'results/v4r_summary.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
