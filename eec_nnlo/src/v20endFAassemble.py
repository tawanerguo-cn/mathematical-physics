"""Evaluate the last two rays, then collect angular sectors without overlap."""
from v20endFAvert import run as vertical
from v20endFAhor import runh
from v20endFAword import formwords
from v20endFApoleexact import run as exact
from v20endFAtable import read
from v20jet4 import results
import sympy as s
import json

def solve(idx,case):
    ref=results/'v20endFApole_60_0_4.json'
    f=results/f'v20endFApole_{idx}_{case}_4.json'
    assert f.stat().st_mtime>=ref.stat().st_mtime
    vertical(idx,case)
    runh(idx,case)
    formwords(idx,case)
    return exact(idx,case)

def collect(idx):
    files=[f'v20endFAcore_{idx}_4.json']
    if idx!=61:files.extend([f'v20endFAcore_{idx+1000}_4.json',
            f'v20endFApoleexact_{idx}_0_4.json',f'v20endFApoleexact_{idx}_1_4.json'])
    values={}
    for name in files:
        d=read(name)
        for p,v in zip(d['powers'],d['b']):
            values[p]=s.expand(values.get(p,0)+s.sympify(v))
    return values

def subtotal():
    from v20endFAsplit import split60
    from v20endFAang import groups
    from v20endFApoleang import records
    first,_,_=split60(4)
    tables={}
    for idx in (60,61,62,63):
        source=[row for row in groups()[idx][2]if row[0]==4]
        no_pole=len([row for row in source if min(row[3][1],row[3][4])>=0])
        assert no_pole==read(f'v20endFAcore_{idx}_4.json')['records']
        angular=[len(records(idx,4,i))for i in (0,1)]
        pending=sum(map(len,first.values()))if idx==60 else 0
        assert no_pole+sum(angular)+pending==len(source)
        values=collect(idx)
        assert not any(v.free_symbols for v in values.values())
        tables[idx]=dict(source=len(source),without_t=no_pole,poles=angular,omitted=pending,
                         b=values,epsilon={j:(-1)**(j%2)*v for j,v in values.items()})
    total={j:s.expand(sum(t['epsilon'][j]for t in tables.values()))for j in range(-7,2)}
    assert not any(total[j]for j in range(-7,-3))
    out=dict(scope='K3q;4 FAf. Groups 60-63. Excludes 126 rows of group 60 with m3=-1 and T=03 or 23.',
             epsilon=total,terms=tables,omitted=sum(t['omitted']for t in tables.values()))
    (results/'v20endFAcore_sum.json').write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        idx,case=map(int,arg.split(','))
        solve(idx,case)
        if case:print('combined',idx,collect(idx),flush=True)
