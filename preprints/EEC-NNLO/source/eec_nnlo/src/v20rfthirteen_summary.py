"""Independent ledger: native 023 poles are never added to their IBP descendants."""
import json,gzip,hashlib,sys
from collections import Counter,defaultdict
from pathlib import Path
import sympy as sy
from v20rfthirteen import results,source,emit
from v20input import colors
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def report():
    rays=results/'v20rfthirteen_fan.json'
    fan=json.loads(rays.read_text('utf8'))
    assert not fan['unshifted']
    powers=results/'v20rfthirteen_powers.json'
    if not powers.exists():
        from v20rfthirteen_powers import main as compute_bounds
        compute_bounds()
    if 'raywise'not in json.loads(powers.read_text('utf8')):
        from v20rfthirteen_poles import main as refine_bounds
        refine_bounds()
    low=json.loads(powers.read_text('utf8'))['lower']
    assert low.keys()==fan['rows'].keys()
    assert all(z.keys()==fan['rows'][k]['count'].keys() for k,z in low.items())
    paths=[results/f'v20rfthirteen_{s}.json'for s in ['rows','children']]
    result={}
    for p in paths:
        if p.exists():
            data=json.loads(p.read_text('utf8'))
            assert result.keys().isdisjoint(data)
            result.update(data)
    assert result.keys()<=fan['rows'].keys()
    scopes=defaultdict(list)
    for k,r in fan['rows'].items():
        scopes['native' if k.isdecimal() else k.split(':')[0]].append(k)
    table={}
    for scope,keys in scopes.items():
        totals=Counter();done=Counter();expected=Counter();partial=Counter()
        values=defaultdict(lambda:defaultdict(int))
        left=[];lower=[]
        for k in keys:
            r=fan['rows'][k]
            for c,t in r['count'].items():
                totals[c]+=t;expected[c]+=1
            if k not in result:
                left.append(k)
                lower.extend(low[k].values())
                continue
            a=result[k]
            assert all(r[u]==a[u]for u in ['I','p','J','count']),k
            assert r['count'].keys()==a['b'].keys(),k
            if a['method']=='triangle':
                assert a.get('energy_v2'),k
                assert 'energy_v2'in json.loads((results/a['table']).read_text('utf8')),k
            if scope!='native':assert a['tag']==scope
            for c,t in r['count'].items():
                done[c]+=t;partial[c]+=1
                if a['b'][c]:lower.append(min(map(int,a['b'][c])))
                for j,v in a['b'][c].items():
                    assert -8<=int(j)<=0
                    assert low[k][c]<=int(j),(k,c,j,low[k][c])
                    q=sy.sympify(v)
                    assert not q.atoms(sy.Float)
                    values[c][int(j)]+=q
        by={c:dict(label=colors[int(c)],known_rows=done[c],rows=totals[c],known_units=partial[c],units=expected[c],
                b={str(j):str(sy.expand(w))for j,w in sorted(values[c].items())if sy.expand(w)})for c in sorted(totals)}
        t=dict(complete=not left,groups=len(keys),known_groups=len(keys)-len(left),units=sum(expected.values()),
               known_units=sum(partial.values()),rows=sum(totals.values()),known_rows=sum(done.values()),
               lower_bound_per_unit=min(lower,default=1),missing_groups=left,by_color=by)
        print(scope,{k:v for k,v in t.items()if k not in ('missing_groups','by_color')})
        table[scope]=t
    complete=all(r['complete']for r in table.values())
    coverage='All units through b^0. Omitted powers below b^1 vanish.' if complete else 'Partial sums include evaluated units only.'
    out=dict(N=1,convention=f'K, b=-epsilon. {coverage} S, J and direct include their own common inverse factors and are separate from native.',
        complete=complete,sha256={p.name:digest(p)for p in [source,rays,powers,*paths]if p.exists()},tables=table)
    emit(results/'v20rfthirteen_summary.json',out)
    return out
if __name__=='__main__':report()

