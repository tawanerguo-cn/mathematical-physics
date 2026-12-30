"""Compute the two-beta, two-dlog non-factorizing quotient integrals."""
from v20backexc_canon import *
from v20treecalc import action,mzv
from v20rayform import Mat,Set,add,eye,ring,fkey
from flint import fmpq_series as Series,ctx
import sympy as sy

N=4
def bfact(a,c):
    """Returns b*B(m+a*b,n+c*b) with the ratio of three regular gammas removed."""
    one=Series([1],prec=N+1)
    b=Series([0,1],prec=N+1)
    @lru_cache(None)
    def f(n,h,inv):
        if n>0:t=prod((j+h*b for j in range(1,n)),start=one)
        else:t=prod((j+h*b for j in range(n,0)),start=one)*h
        return t.inv()if ((n>0)==inv) else t
    @lru_cache(None)
    def beta(m,n):
        shift=1-int(m<=0)-int(n<=0)+int(m+n<=0)
        assert shift>=0
        return (b**shift)*f(m,a,False)*f(n,c,False)*f(m+n,a+c,True)
    return beta

def gamma_pref(s):
    logs=[sy.S.Zero,sy.S.Zero]
    for k in range(2,5):
        t=sum(a**k+c**k-(a+c)**k for a,c in s)
        logs.append(sy.Rational(str(t))*(-1)**k*sy.zeta(k)/k)
    logs[0]=sy.S.One
    logs[4]+=logs[2]**2/2
    return logs

def read_rows(x):
    R,p=init(x);g=p[3]
    gs={}
    T=defaultdict(Counter)
    for c,j,P,Q1 in x['rows']:
        d=readpoly(R,Q1)
        k=int(d.total_degree())//int(g.total_degree())
        assert k in (7,8,9)
        if k not in gs:gs[k]=g**k
        assert d==gs[k]
        for m,a,u in P:
            T[c][(*m,0,-k),j]+=Q(a,u)
    return dict(T)

def evaluate(x,seed=101,alternative=False,show=False,rows=None):
    ctx.cap=max(8,ctx.cap)
    A=slopes(x,seed)
    candidates=[z for z in options(x,A)if z[0]==0]
    assert candidates
    _,vw,M,L,C,s,t=candidates[-1 if alternative else 0]
    B=[bfact(a,c)for a,c in s]
    pref=gamma_pref(s)
    b=Series([0,1],prec=N+1)
    X,Y=ring().gens()[:2]
    factors=(X,Y,1+X,1+Y,1+X+Y)
    D={}
    for f,a in zip(factors,t):add(D,f,eye(1),a)
    K=Set(D)
    indices=[K.lookup[fkey(f)]for f in factors]
    out={}
    if rows is None:rows=read_rows(x)
    for c,T in rows.items():
        E={}
        for (m,j),a in T.items():
            pairs,f=powers(L,C,m)
            w=a*(b**j)
            for beta,p in zip(B,pairs):w*=beta(*p)
            z=[0]*len(indices)
            for i,h in enumerate(indices):z[h]=f[i]-int(i<2)
            z=tuple(z)
            E[z]=E.get(z,0)+w
        assert all(w.prec>N for w in E.values())
        V={z:Mat([[w[i]]for i in range(N+1)]) for z,w in E.items() if w}
        U=action(D,V,(1,0)if alternative else (0,1),mzv(N),N,show)
        out[c]=[sy.expand(sum(U[i]*pref[k-i]for i in range(k+1)))for k in range(N+1)]
    return out

def table(check=False):
    out={};seeds=(101,211)
    path=results/'v20backexc.json'
    if check:expected=json.loads(path.read_text(encoding='utf8'))
    t=time.time()
    for seed in seeds:
        tab=[];out[str(seed)]=tab
        for n,x in enumerate(entries()):
            u=evaluate(x,seed,alternative=check)
            row={k:x[k]for k in ('i','r','order')}
            row['b']={}
            for c,a in sorted(u.items()):
                assert not any(a[:3]),(seed,n,c,a)
                row['b'][str(c)]={str(i):str(a[i+N])for i in (-1,0)}
            if check:assert row==expected[str(seed)][n],(row,expected[str(seed)][n])
            tab.append(row)
            print(seed,n,x['i'],round(time.time()-t,2),row['b'],flush=True)
        assert len(tab)==len(signatures())==37
    if check:assert out==expected
    else:path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out

if __name__=='__main__':
    import sys
    table('--check'in sys.argv)
