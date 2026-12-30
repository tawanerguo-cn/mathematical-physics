"""Collect non-overlapping completed k=ell=0 groups including all n<0."""
from v20r00 import s,json,groups,results,defaultdict
import os
def merge(limit=0,require_all=False):
    count=0;done=[];missing=[]
    acc=defaultdict(int)
    for i,((N,E),v)in enumerate(groups().items()):
        path=results/f'v20r00_{i:02d}_{limit}.json'
        pent=results/f'v20rmv_00_{i}_{limit}.json'
        if pent.is_file():path=pent
        if limit<0 and not path.exists():
            for name in ('v20rmv_00','v20r00'):
                full=results/f'{name}_{i:02d}_0.json'
                if full.is_file():
                    path=full
                    break
        if not path.is_file():
            missing.append(i)
            continue
        a=json.loads(path.read_text(encoding='utf8'))
        assert list(N)==a['N']and list(E)==a['E']and a['limit']>=limit
        assert [g for g,*_ in v]==a['ids']
        count+=len(v);done.append(i)
        for c,n,h,bp,z in a['terms']:
            if n>limit:continue
            assert h==0 and bp<=0
            acc[c,n,h,bp]+=s.sympify(z)
    terms=[[*k,str(s.expand(z))]for k,z in sorted(acc.items())if s.expand(z)]
    if require_all:assert not missing,missing
    if not missing:assert count==965
    out=dict(scope='Bare RV, k=ell=0, Born-normalized coefficient of a^3 dz. Multiply by z^(n+b), b=-epsilon. No UV.',columns=['color','n','logpower','bpower','coefficient'],through_n=limit,covered_rays=count,total_rays=965,complete=not missing,groups=done,missing_groups=missing,terms=terms)
    tag='partial'if missing else 'sum'
    if limit:tag+=f'_{limit}'
    dest=results/f'v20r00_{tag}.json'
    tmp=dest.with_suffix(f'.{os.getpid()}.part')
    tmp.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    os.replace(tmp,dest)
    print('rays',count,'missing',missing,'terms',len(terms))
    print('check',[(c,n,bp,z)for c,n,_,bp,z in terms if n<-1 or bp<-4])
    return out
if __name__=='__main__':
    import sys
    merge(int(sys.argv[1])if len(sys.argv)>1 else 0)
