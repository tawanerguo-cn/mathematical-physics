"""One universal rational projection for every n of the b^-2 RV01 term.
The 4x3x20 constants multiply rational Taylor/Laurent coefficients, without
a fresh special-function evaluation for each colour or order."""
from collections import defaultdict
import json,sys,gzip
from functools import lru_cache
from v20r01_sum import s,pref,masters,results,colors
from v20r01_reduce import coeff
from v20r01_source import folder
from v20rvjet_rat import R,P,Q

L=s.log(2)
basis=(s.S.One,L,L**2,s.pi**2,L**3,L*s.pi**2,s.zeta(3))
def decompose(expr):
    out=[s.S.Zero]*len(basis)
    for t in s.Add.make_args(s.expand(expr)):
        if t:
            v,b=t.as_coeff_Mul()
            out[basis.index(b)]+=v
    return out

@lru_cache(None)
def weights():
    M=masters(3)
    r,B=pref(3)
    a=r.series(0)
    V=[s.expand(sum(a.get(j-3,0)*B[i-j]for j in range(i+1)))for i in range(4)]
    assert V[0]==1
    return [[[decompose(sum(V[k]*M[j][h-k][i]for k in range(1+h)))for i in range(20)]for j in range(3)]for h in range(4)]

def contract(T,W):
    ans=defaultdict(lambda:[s.S.Zero]*len(basis))
    for (c,n,j,i),v in T:
        assert v.val()>=-2
        for k,q in v.series(1).items():
            for t,a in enumerate(W[1-k][j][i]):
                if a:ans[colors[c],n][t]+=q*a
    return ans

def source(n):
    if n<=0:yield from coeff(0);return
    with gzip.open(folder(f'next{n}')/'coeff.gz','rt',encoding='utf8')as f:
        for line in f:
            k,u,v=json.loads(line)
            yield tuple(k),R(P(list(map(Q,u))),P(list(map(Q,v))))

def report(nmax):
    W=weights()
    A={}
    for n in range(nmax+1):
        A.update(contract(source(n),W))
        file='v20r01_sum.json'if not n else f'v20r01_next{n}_poles.json'
        ref=json.loads((results/file).read_text(encoding='utf8'))['terms']
        for c,k,d,j,q in ref:
            if j!=-2:continue
            assert not d
            assert A[c,k]==decompose(s.sympify(q))
        expected={(c,k)for c,k,d,j,q in ref if j==-2}
        assert expected=={(c,k)for (c,k),v in A.items()if (k==n or (n==0 and k<0))and any(v)}
    entries=[[c,k,*map(str,v)]for (c,k),v in sorted(A.items())if any(v)]
    obj=dict(scope='RV01 b^-2, z^(n+2b), fixed rational projection. Basis coefficients W[h][letter][component][basis] multiply [b^(1-h)] of coeff.gz.',
             basis=list(map(str,basis)),weights=W,maximum=nmax,rational_rows=entries)
    (results/'v20r01_pole_basis.json').write_text(json.dumps(obj,separators=(',',':'),default=str)+'\n',encoding='utf8')
    print('basis',basis,flush=True)
    print(*entries,sep='\n',flush=True)
if __name__=='__main__':report(int(sys.argv[1])if len(sys.argv)>1 else 0)
