"""Mixed three- and four-particle denominators with one flavour trace."""
from v20treecalc import *
from v20star import Star
from v20jetline import at_path
from v20raychoose import paths

def plans():
    d=json.loads((results/'v20jetF13_partition.json').read_text(encoding='utf8'))
    tab=[(tuple(r['I']),tuple(r['p']),tuple(r['J']))for r in d['rows']if r['owner']=='root']
    tab+=sorted(k for k in cases(4)if k[0]in((7,15),(7,15,15)))
    for k in tab:
        I,p,J=k
        if 4 not in p and p not in [(0,2),(1,3)]and len(p)<=2:
            yield k,'star'
        elif p==(4,) and not 14 in J:
            yield k,'transfer'
        elif p in [(0,4),(1,4),(2,4)]:yield k,'fraction'
        elif p==(4,):yield k,'shift'
        elif len(p)==2 and 4 in p:yield k,'chain'
        else:yield k,'independent'
def single(key,method,show=False):
    if method=='star':return evaltree(key,4,show,kind=Star)
    if method=='transfer':return evaltree(key,4,show)
    if method=='fraction':
        from v20fraction import FractionChart
        return evaltree(key,4,show,kind=FractionChart)
    raise NotImplementedError((key,method))
def key(v):
    return tuple(v['I']),tuple(v['edges']),tuple(v['J'])
def run(which):
    p=results/('v20jaf_'+which+'.json')
    rows=json.loads(p.read_text(encoding='utf-8'))['rows']if p.exists()else []
    seen={key(v)for v in rows}
    K=[k for k,m in plans()if m==which]
    assert seen<=set(K)
    for k in sorted(K,key=lambda k:(len(k[1]),len(cases(4)[k]),k)):
        if k in seen:continue
        now=time.monotonic()
        print('start',k,len(cases(4)[k]),flush=True)
        v=single(k,which)
        rows.append(v);seen.add(k)
        H=dict(method=which,color='FAf',powers=list(range(-5,2)),complete=seen==set(K),
               total=sumrows(rows),rows=rows)
        p.write_text(json.dumps(H,indent=2)+'\n',encoding='utf-8')
        print('ok',k,H['total']['count'],round(time.monotonic()-now,2),flush=True)
        gc.collect()
    print('all',which,sumrows(rows),flush=True)
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:run(arg)
