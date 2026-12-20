"""Compare the accelerated folded recurrence with independent archived projections."""
from v20r00 import *
from v20r00_pack import prepare_fast
from v20r00_fast import push
from v20kernel import raw_loop

def compare(i,limit,colors_subset=None):
    prior=json.loads((results/f'v20r00_{i:02d}_{limit}.json').read_text(encoding='utf8'))
    N,E=list(groups())[i]
    cost,sizes,p,path=best(N,E)
    D,A=prepare_fast(N,E,p,limit,None)
    raw_loop.cache_clear();gc.collect()
    T=defaultdict(int)
    terms=0
    for (c,n),U in A.items():
        if colors_subset and c not in colors_subset:continue
        d,_=push(D,U,path,False)
        for k,q in d.items():T[colors[c],n,k]+=s.sympify(q)
        terms+=1
    for col,n,l,k,q in prior['terms']:
        if colors_subset and colors.index(col)not in colors_subset:continue
        T[col,n,k]-=s.sympify(q)
    err={k:s.expand(v)for k,v in T.items()if s.expand(v)}
    assert not err,err
    return dict(group=i,limit=limit,channels=terms,coefficients=len(T),errors=0)

if __name__=='__main__':
    report=[compare(36,0),compare(33,-1,[0]),compare(61,-1,[6])]
    print(report)
    (results/'v20r00_fold_check.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
