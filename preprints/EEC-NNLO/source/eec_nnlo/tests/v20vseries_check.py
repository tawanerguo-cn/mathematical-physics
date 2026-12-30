"""Exact cross checks and rigorous finite-precision resummation of the whole VV."""
import time,json,gzip
from hashlib import sha256
from collections import defaultdict
from math import comb
import sympy as sp
from flint import fmpq as Q, fmpq_poly as P, ctx,arb
import v20vv as vv
import v20vseries as v
from v20vseries_half import normal,mzv,endpoint,bitwords
import numpy as np

def elementary(zrows,N):
    """Independent tree/log/dilog projection at b^-4 and b^-3."""
    t=json.loads((v.RES/'v20hardpole_exact.json').read_text(encoding='utf8'))['elementary']
    z,L,M,D=sp.symbols('z L M D')
    basis={sp.Symbol(k):sp.sympify(s,locals={'z':z,'L':L,'M':M,'D':D})for k,s in t['basis'].items()}
    n=N+6
    Bs=[P([1]),P([0]+[Q(-1,i)for i in range(1,n)]),P([0]+[Q(1,i*i)for i in range(1,n)])]
    count=0
    for c,row in zip(v.COLORS,t['cuts']['VV']):
        for b,expr in zip((-4,-3),row):
            w=sp.Poly(sp.cancel(z**5*(1-z)*sp.sympify(expr).xreplace(basis)),z,L,M,D,domain=sp.QQ)
            expected=defaultdict(P)
            for (i,k,m,d),u in w.terms():
                a=Bs[1].pow_trunc(m,n).mul_low(Bs[2].pow_trunc(d,n),n).left_shift(i)
                expected[k]+=a*Q(int(u.p),int(u.q))
            for k in range(5):
                src=zrows.get((b,c,k,0),P())
                assert (src*P([1,-1])).left_shift(4).truncate(n)==expected[k].truncate(n),(b,c,k)
                for j in (1,2,3):assert not zrows.get((b,c,k,j))
                count+=1
    return count

def lagrange(zrows,xrows,N,indices):
    """Coefficient extraction by a change of residue, without series reversion."""
    t=defaultdict(P)
    L=P([0]+[Q((-1)**(j+1),j) for j in range(1,N+2)])
    logs=[L.pow_trunc(k,N+2)for k in range(5)]
    for (b,c,k,j),p in xrows.items():
        for r in range(k+1):
            t[b,c,r,j]+=p.mul_low(logs[k-r],N+2)*Q(comb(k,r),2**r)
    assert t.keys()==zrows.keys()
    count=0
    for n in indices:
        q=2*n-1
        a=[Q(1)]
        for i in range(1,n+2):a.append(a[-1]*Q(q+1-i,i))
        scale=P(a)*P([1,-1])*(Q(4)**(-n))
        for key,p in t.items():
            assert scale.mul_low(p,n+2)[n+1]==zrows[key][n+1],(n,key)
            count+=1
    return count

def maximum(a):return max(t.abs_upper()for t in a.flat)
def num(x,n=9):return x.mid().str(n,radius=False)
def fmt(A):return [[num(x,42)for x in y]for y in A]
def check(z):
    ref=vv.enclose(z,57)
    out=[]
    for coord,n in [('z',48),('z',96),('z',192),('x',32),('x',64),('x',192)]:
        w=v.enclose(z,n,coord,digits=83,details=True)
        gap=maximum(w['sum']-ref)
        tail=maximum(w['tail'])
        assert all(a.overlaps(b)for a,b in zip(w['total'].flat,ref.flat))
        out.append(dict(coord=coord,n=n,max_abs_diff=num(gap),max_tail_bound=num(tail),
                        interval_overlaps=35,sum=fmt(w['sum'])))
        print(z,coord,n,num(gap),num(tail),flush=True)
    return dict(ordinary_GPL=fmt(ref),gpl_radius=num(max(t.rad()for t in ref.flat)),checks=out)

def run():
    a=v.table();b=v.table(192,'x')
    for r in range(6):
        for w in bitwords(r):assert normal(endpoint(w))==normal(mzv(w))
    m=elementary(a,192);print('elementary',m,flush=True)
    ks=[-1,0,1,2,5,17,39,64,112,192]
    n=lagrange(a,b,192,ks)
    print('lagrange',n,flush=True)
    direct=v.generate(10)
    assert a.keys()==direct.keys()
    for k,row in direct.items():assert row==a[k].truncate(12)
    words={w for r in v.archive().values()for w,j,p in r}
    with ctx.workdps(87):
        points={z:check(z)for z in ('0.37','0.5')}
    report=dict(scope='UV-renormalised, IR-unsubtracted VV. Exact z^n log^k(z) times 1,zeta2,zeta3,zeta2^2. B powers -4 to 0. No endpoint contacts.',
       sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (v.SRC if hasattr(v,'SRC')else v.RES/'v20vv_gpl.json.gz',v.WORDS,v.CACHE)},
       powers=v.POWERS,colors=v.COLORS,basis=v.BASIS,words=len(words),blocks=len(v.archive()),
       records=sum(len(p)for p in v.archive().values()),rows=len(a),elementary_b_minus4_minus3_log_rows=m,
       exact_nmin=-1,exact_nmax=192,lagrange_indices=ks,lagrange_checks=n,
       coefficients={str(i):{k:[[[str(x)for x in row]for row in v.coefficient(i,j,k)]for j in v.POWERS]
                     for k in v.COLORS}for i in (-1,0,1)},points=points)
    (v.RES/'v20vseries_checks.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
