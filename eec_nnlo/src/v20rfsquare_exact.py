"""Transport the rational square coefficients to exact Laurent polynomials."""
import json
from functools import lru_cache
from collections import defaultdict
from time import perf_counter
import sympy as s
from v20jetsquare_exact import periods,outer,inner,norm,mult
from v20rfsquare import results

def load(N):
    D={}
    for f in sorted(results.glob(f'v20rfsquare_N{N}_g*.json')):
        q=json.loads(f.read_text(encoding='utf8'))
        assert q['N']==N and sum(x['count']for x in q['rows'].values())==q['count'],str(f)
        D[q['i']]=q
    assert D
    if N==1:assert sorted(D)==[45,46,47,48,144,145,146,147]
    return D

def solve(N=1):
    D=load(N)
    n,={v['cap']-1 for v in D.values()}
    assert n>=5
    G=periods(n);Y=inner(G,n)
    T={a:outer(a,G,n)for a in (7,13)}
    P={a:norm(a,n)for a in (7,13)}
    def blank():return [s.S.Zero]*(n+1)
    @lru_cache(None)
    def basis(a,j,h,l):
        u=[r[j]for r in T[a]]
        if a==7:u=mult(u,[r[l]for r in Y[h]])
        else:assert h==l==-1
        return mult(u,P[a])
    def compute(a,x):
        sums=blank()
        for j,h,l,A in x['periods']:
            v=mult(basis(a,j,h,l),list(map(s.Rational,A))+blank())
            for i,w in enumerate(v):sums[i]+=w
        return [s.expand(z)for z in sums]
    rows=[]
    by=defaultdict(lambda:defaultdict(blank));sub=defaultdict(lambda:defaultdict(blank))
    total=[blank()for _ in range(5)]
    audit={};count=0
    for i,A in sorted(D.items()):
        a=A['I'][0]
        audit[i]={k:v for k,v in A.items()if k!='rows'}
        audit[i]['by_color']=Counter({c:sum(v['count']for v in A['rows'].values()if v['c']==c)for c in range(5)})
        count+=A['count']
        for x in A['rows'].values():
            v=compute(a,x)
            c=x['c']
            assert all(not s0.free_symbols for s0 in v)
            for j,z in enumerate(v):
                by[i][c][j]+=z;sub[a][c][j]+=z;total[c][j]+=z
            rows.append(dict(i=i,c=c,edge=x['edge'],count=x['count'],b=v))
        print('exact',i,len(A['rows']),flush=True)
    def decimal(v):return [str(s.N(x,31))for x in v]
    total=[[s.expand(t)for t in L]for L in total]
    assert all(v[0]==0 for v in total),total
    out=dict(N=N,scope='RR four-body coefficient z^(N-1+3b) for I=(7,7,15[^2]),(13,13,15[^2]); K convention. Divide by 16 for the Born-normalized spectrum.',
             colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-5,n-4)),audit=audit,count=count,
             b=total,b_numbers=[decimal(v)for v in total],
             spectrum_b=[[s.expand(x/16)for x in v]for v in total],
             epsilon=[[(-w if (j-5)%2 else w)for j,w in enumerate(v)]for v in total],
             by_group_b=by,by_cluster_b=sub,by_edge=rows)
    (results/f'v20rfsquare_N{N}_answer.json').write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf8')
    for c,v in enumerate(total):print(c,v,flush=True)
    return out
from collections import Counter
if __name__=='__main__':solve()

