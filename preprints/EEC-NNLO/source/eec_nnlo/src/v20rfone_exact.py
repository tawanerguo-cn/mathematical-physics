"""One-triple exact projection on the v20jetone logarithmic periods."""
from v20rfone_data import work,results,json,defaultdict
from v20input import colors
from v20jetone_exact import periods,bottom,transport,expgen,mult,word_numeric
import sympy as s
from functools import lru_cache
from mpmath import mp
from time import perf_counter

def combine(terms,n):
    pref=expgen(lambda j:2**j+2*(-2)**j+(-6)**j-(-3)**j-(-8)**j,n)
    norm=mult(pref,[2*(-1)**j*(j+1)for j in range(n+1)])
    bub=mult(norm,[2*t for t in expgen(lambda j:2*(-1)**j-(-2)**j,n)])
    def proj(v):
        a=mult(norm,v[False]);b=mult(bub,v[True])
        return [s.expand(x+y)for x,y in zip(a,b)]
    return {key:proj(v)for key,v in terms.items()}

@lru_cache(None)
def basis(n):
    G=periods(n)
    return G,bottom(G,n,0),bottom(G,n,2)
@lru_cache(None)
def table(arg,n):
    file=work/f'v20rfone_basis_{arg}_{n}.json'
    if file.exists():
        return {(j,l):list(map(s.sympify,v)) for j,l,v in json.loads(file.read_text(encoding='utf8'))}
    G,B,M=basis(n)
    R=transport(arg,G,n,B,M)
    T={(j,l):[w[l] for w in V] for j,V in enumerate(R)for l in range(len(V[0]))}
    file.write_text(json.dumps([[j,l,list(map(str,t))]for (j,l),t in T.items()])+'\n',encoding='utf8')
    return T

def solve(tag='native',separate=True):
    inp=results/f'v20rfone_{tag}_rows.json'
    data=json.loads(inp.read_text(encoding='utf8'))
    n=data['cap']-1
    tic=perf_counter()
    ans=defaultdict(lambda:defaultdict(lambda:[s.S.Zero]*(n+1)))
    grouped=defaultdict(list)
    for i,c,arg,j,l,row in data['rows']:
        grouped[arg].append((i if separate else -1,c,j,l,row))
    for arg,V in grouped.items():
        R=table(arg,n)
        for i,c,j,l,row in V:
            x=ans[i,c][l%3==0]
            U=R[j,l]
            for t,q in enumerate(row):
                if q=='0':continue
                h=s.Rational(q)
                for k in range(n+1-t):
                    if U[k]:x[t+k]+=h*U[k]
        print('collected',arg,round(perf_counter()-tic,2),flush=True)
    out=combine(ans,n)
    S={c:[s.expand(sum((w[l]for (i,col),w in out.items()if col==c),s.S.Zero))for l in range(n+1)]for c in range(len(colors))}
    print('constants',set().union(*(v.free_symbols for row in S.values()for v in row)))
    report=dict(scope=tag,powers=list(range(-5,n-4)),counts=data['counts'],b=S,by_group=[[i,c,v]for (i,c),v in sorted(out.items())])
    (results/f'v20rfone_{tag}_triple.json').write_text(json.dumps(report,indent=1,default=str)+'\n',encoding='utf8')
    print(S,round(perf_counter()-tic,2))
if __name__=='__main__':solve()

