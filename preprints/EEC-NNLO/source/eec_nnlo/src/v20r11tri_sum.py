"""Exact contraction of the shifted triangle rows through b^0."""
from v20r11tri import lp,cache,label,COLORS,CHAINS,results
from flint import fmpq as Q
from collections import defaultdict
from functools import lru_cache
import sympy as sy
import gzip,json,time


archive=results/'v20r11tri_rows.json.gz'


def save():
    counts=json.loads((cache/'counts.json').read_text(encoding='utf8'))
    rows=[]
    for c in COLORS:
        for j in range(3):
            D=json.loads((cache/f'reduced_{label(c)}_{j}.json').read_text(encoding='utf8'))
            rows.append((c,j,D))
    archive.write_bytes(gzip.compress(json.dumps(dict(counts=counts,rows=rows),separators=(',',':')).encode(),mtime=0))


@lru_cache(None)
def decompose(expr):
    return [(Q(str(a)),z)for t in sy.Add.make_args(sy.expand(sy.sympify(expr)))
            if t for a,z in [t.as_coeff_Mul()]]


def contract(cols,j):
    V=json.loads((results/f'v20rvjet_icore_K{j}.json').read_text(encoding='utf8'))
    assert len(V)==6
    G,={tuple(g)for c,T in cols for i,g,L in T}
    F=lp.reg(G)
    out={}
    for c,D in cols:
        A=[defaultdict(Q)for _ in range(7)]
        for i,g,L in D:
            for n,x in enumerate(L[:7]):
                if x=='0':continue
                s=Q(x)
                assert n>=1
                for m in range(7-n):
                    for a,h in decompose(V[m][i]):A[n+m][h]+=s*a
        B=[sum((sy.Rational(str(w))*h for h,w in t.items()if w),sy.S.Zero)for t in A]
        out[c]={k-6:sy.expand(sum(F[m]*B[k-m]for m in range(k+1)))for k in range(7)}
    decompose.cache_clear()
    return out


def collect():
    init=time.monotonic()
    src=json.loads(gzip.decompress(archive.read_bytes()))
    counts=src['counts'];rows=src['rows']
    assert {tuple(M)for c,M,r,n in counts}==set(CHAINS)
    assert sum(n for c,M,r,n in counts)==51348
    assert sum(n for c,M,r,n in counts if not r)==11546
    tot={c:defaultdict(lambda:sy.S.Zero)for c in COLORS}
    blocks=[]
    for j in range(3):
        cols=[(c,D)for c,k,D in rows if j==k]
        assert sorted(c for c,D in cols)==sorted(COLORS)
        T=contract(cols,j)
        for c,D in T.items():
            for k,y in D.items():
                if y:blocks.append((c,j,k,str(y)))
                tot[c][k]+=y
        print('stage',j,'seconds',round(time.monotonic()-init,2),flush=True)
    out=[]
    for c,T in tot.items():
        S={k:sy.expand(T[k])for k in range(-6,1)}
        for k,m in S.items():
            if m:out.append([c,0,0,k,str(m)])
        print(c,[str(v.evalf(13))for v in S.values()],flush=True)
    f=results/'v20r11tri_sum.json'
    data=dict(scope='Bare RV 11, NLP, b=-epsilon, z^(3b) stripped, no UV.',
              normalization='bare RV a^3 / Born, b=-epsilon, z^(3b)',
              prefixes=[[0,1,7],[0,3,7]],chains=CHAINS,rows=len(rows),
              scalar=counts,terms=out,charts=blocks)
    f.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    return data


if __name__=='__main__':
    import sys
    if '--pack' in sys.argv:save()
    collect()
