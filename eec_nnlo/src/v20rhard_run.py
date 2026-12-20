"""Run exact samples at the connected RR ledger indices. All calculations single-threaded."""
from v20rhard_knot import *
@lru_cache(None)
def plans():
    return tuple(json.loads((results/f'v20rhard_{t}.json').read_text(encoding='utf8'))['rows']
                 for t in ('scan','fold'))
def coefficient(i,e,L,n,col,show=False):
    """Evaluate one colour and n of a raw connected RR group through b^0."""
    if n<0 or not isinstance(n,int):raise ValueError(n)
    base,folding=plans()
    p=base[str(i)];e=tuple(e)
    assert e==tuple(p['masks'])and len(L)==p['count']
    if not any(q[0]==col for q in L):raise ValueError((i,col))
    if p['kind']=='scaleless':
        return dict(i=i,e=e,n=n,c=col,records=sum(q[0]==col for q in L),scaleless=True,b={})
    if p['kind']=='MZV':
        return solve(i,e,L,n,col,gauge=p['gauge'],order=p['order'],show=show)
    branches=folding[str(i)]['fold']
    assert all(v['gauge']==4 and v['chart'].endswith('_H')and v['kind']=='MZV'for v in branches)
    paths={tuple(v['knots']):v['order']for v in branches}
    return solve_fold(i,e,L,n,col,paths=paths,show=show)
def stream(ids,ns=(0,),colors=None,show=False):
    """Consume only requested groups. A caller may save after each yielded colour."""
    wanted=set(ids)
    if wanted-set(map(int,plans()[0])):raise ValueError('only the 497 connected groups are supported')
    ns=tuple(ns)
    for i,e,L in data(wanted):
        allowed={r[0]for r in L}
        if colors is not None:allowed.intersection_update(colors)
        for n in ns:
            for c in sorted(allowed):
                yield coefficient(i,e,L,n,c,show)
                gc.collect()
def second():
    i,e,L=next(data([626]))
    r=solve(i,e,L,2,gauge=2)
    a=dict(scope='ordinary x^2 coefficient of Q, b=-epsilon, G3 and external factors excluded',rows=[r])
    (results/'v20rhard_n2.json').write_text(json.dumps(a,indent=1)+'\n',encoding='utf8')
    print(r,flush=True)
def record(main,alternate,reason,branch=False):
    checkeq(main,alternate)
    if branch:
        for q,u in zip(main['branches'],alternate['branches']):
            assert q['knots']==u['knots']
            checkeq(q,u)
    main.setdefault('crosschecks',[]).append(dict(reason=reason,exact=True,check=alternate))
def run():
    t=time.monotonic()
    table=[]
    for i,e,L in data([187,192,222,510,561,584,626]):
        print('block',i,e,round(time.monotonic()-t,1),flush=True)
        if i in (222,510):
            for c in sorted({v[0]for v in L}):
                a=coefficient(i,e,L,0,c)
                if i==510 and c==0:
                    alt=solve_fold(i,e,L,0,c,shifted=True)
                    record(a,alt,'joint inverse powers via an auxiliary additive positive mass',True)
                table.append(a);print(c,a['b'],flush=True)
        else:
            for n in range(2 if i in (187,626)else 1):
                a=coefficient(i,e,L,n,L[0][0])
                if i==561:
                    record(a,solve_fold(i,e,L,n,a['c']),'inverse Laplace divided differences')
                else:
                    record(a,solve(i,e,L,n,gauge=3,full=True),'spectator gauge 3 and all singleton masses retained')
                table.append(a);print(n,a['b'],flush=True)
        gc.collect()
    obj=dict(scope='ordinary x^n coefficient of Q, b=-epsilon, G3 and angular factors excluded',
             input='results/v20_RR.jsonl.gz',b_max=0,rows=table)
    (results/'v20rhard_samples.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    print('OK',len(table),round(time.monotonic()-t,1),flush=True)
if __name__=='__main__':
    import sys
    if '--n2'in sys.argv:second()
    else:run()
