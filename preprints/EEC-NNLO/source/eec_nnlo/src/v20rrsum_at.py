"""Evaluate a fixed RR subset at arbitrary z; never interpolate angle tables."""
import argparse,json
from decimal import Decimal as D,localcontext
from v20rrsum import (get,powers,scope,total,with_weights,limit)
from v20rrsum_eval import evaluate as quartet,ADAPTERS

def canonical(x):
    if x=='C_parameter':return x
    x=D(str(x))
    if not x.is_finite() or not 0<x<1:raise ValueError('Choose a decimal interior angle.')
    if float(x)==0 or float(x)==1 or (float(x)==.5 and x!=D('.5')):
        raise ValueError('Too close to a transport special point for the step selector.')
    return format(x,'f').rstrip('0')

def evaluate(zs,subset='common',ids=None,extra=0,progress=False,cache=True):
    """Return all five orders for exactly the requested set of entire bare RR shapes.

    The immutable 86-id base is always included. ids, when supplied, adds a subset
    of the validated extra ids. Re-evaluate whole systems, then project requested ids.
    """
    zs=[canonical(v)for v in zs]
    if 'C_parameter'in zs and not cache:
        raise ValueError('The 86-family C projection requires its original dimensional-moment solver archives.')
    if not zs or len(set(zs))!=len(zs):raise ValueError('Distinct angles required.')
    if subset not in ('common','midpoint','base'):raise ValueError(subset)
    data=get('v20rrsum');cov=get('v20rrsum_coverage')
    old=set(cov['baseline_ids'])
    solved={int(k):v.removeprefix('v20') for k,v in cov['primary_source_by_extra_id'].items()}
    if ids is None:
        allowed={'base':set(),'common':set(data['common_ids'])-old,'midpoint':set(solved)}[subset]
    else:
        allowed=set(map(int,ids))-old
        if allowed-set(solved):raise ValueError(f'No validated centre data for {sorted(allowed-set(solved))}')
    baseline=get('v20ledger_answer')['values']if cache else {}
    recheck=get('v20ledger_recheck')['values']if cache else {}
    parts={z:[]for z in zs}
    methods={z:{}for z in zs}
    missing=[]
    for z in zs:
        if z in baseline:parts[z].append(baseline[z]);methods[z]['base']='v20ledger_answer'
        elif z in recheck:parts[z].append(recheck[z]);methods[z]['base']='v20ledger_recheck'
        else:missing.append(z)
    if missing:
        import v20ledger_eval as base
        for z,r in base.evaluate(missing,N=132+extra,progress=progress).items():
            parts[z].append(r)
            methods[z]['base']='v20ledger_eval'
    if cache and allowed:
        from v20rrsum import Ledger
        led=Ledger()
        with localcontext()as dc:
            dc.prec=62
            led.primary();led.extra()
    for name in sorted({solved[i]for i in allowed}):
        group={i for i in allowed if solved[i]==name}
        todo={}
        for z in zs:
            for i in group:
                if cache and i in led.tables.get(z,{}):
                    v=led.tables[z][i]
                    parts[z].append({c:a[2:]for c,a in v['data'].items()})
                    methods[z][i]=v['source']
                else:todo.setdefault(z,[]).append(i)
        if not todo:continue
        if name not in ADAPTERS:raise ValueError('Missing all-angle adapter for '+name)
        d=quartet(name,list(todo),extra=extra,progress=progress)
        for z,L in todo.items():
            for i in L:
                k=str(i)
                err=max(D(d['circle_shifts'][k][z]),D(d['archive_shifts'][k]['0.5']))
                if err>=limit:raise ArithmeticError(f'{i} at z={z}, scaled check {err}. Increase extra.')
                parts[z].append({c:a[2:]for c,a in d['by_id'][k][z].items()})
                methods[z][i]='Euler '+name
    assert all(len(t)==len(allowed)+1 for t in parts.values())
    with localcontext()as dc:
        dc.prec=62
        return dict(scope=scope,powers=powers,ids=sorted(old|allowed),sources=methods,
                    values={z:with_weights(total(t))for z,t in parts.items()})

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('z',nargs='+')
    p.add_argument('--subset',choices=('common','base','midpoint'),default='common')
    p.add_argument('--ids',nargs='+',type=int)
    p.add_argument('--extra',type=int,default=0)
    p.add_argument('--fresh',action='store_true')
    p.add_argument('--progress',action='store_true')
    a=p.parse_args()
    print(json.dumps(evaluate(a.z,a.subset,a.ids,a.extra,a.progress,not a.fresh),indent=1))

