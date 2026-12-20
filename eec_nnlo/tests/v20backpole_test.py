"""Open-angle tests and exact elementary comparison, with no fit to real cuts."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20backpole import *
import v20hardpole as hp
import sympy as s
def elementary(N):
    d=json.loads((RES/'v20hardpole_exact.json').read_text(encoding='utf8'))['elementary']
    z,y,L,M,D,Z=s.symbols('z y L M D Z')
    base={s.Symbol(k):s.sympify(v)for k,v in d['basis'].items()}
    n=N+2
    T=table(N,top=-2)
    X=P([0]+[Q(-1,j)for j in range(1,n)])
    U=P([0]+[Q(1,j*j)for j in range(1,n)])
    count=0
    for a,rows in T.items():
        for c,w in zip(COLORS,d['cuts'][a]):
            for b,v in zip((-4,-3),w):
                A=s.cancel(z**5*(1-z)*s.sympify(v).xreplace(base))
                R=s.Poly(A.subs(z,1-y).subs(D,Z-L*M-D),y,L,M,D,Z,domain=s.QQ)
                g=defaultdict(P)
                for (i,h,k,j,d0),t in R.terms():
                    g[k,d0]+=X.pow_trunc(h,n).mul_low(U.pow_trunc(j,n),n).left_shift(i)*Q(int(t.p),int(t.q))
                for k in range(3):
                    for d0 in range(2):
                        t=rows.get((b,c,k,d0),P()).mul_low(P([1,-1])**5,n)
                        assert t==g[k,d0].truncate(n),(a,c,b,k,d0)
                        count+=n
                assert not any(u==b and h==c and (k>2 or j>1)for u,h,k,j in rows)
    return count
def delta(a,r):
    diff=[abs(x-y)for x,y in zip(a.flat,r.flat,strict=True)]
    return dict(absolute=mp.nstr(max(diff),9),scaled=mp.nstr(max(e/(1+abs(v))for e,v in zip(diff,r.flat)),9))
def angles(z,n=6):
    with mp.workdps(48):
        full=evaluate(z,n,top=-1)
        low=evaluate(z,32,top=-2)
        val=hp.evaluate(z)
        three=hp.three(z,30)
        V=projected(32)
        E={a:delta(low[a],r[:,:3])for a,r in val.items()}
        F={a:delta(full[a][:,3:],r[:,3:])for a,r in val.items()}
        T={a:delta(uv.evaluate(z,32,50,rows=V[a])[:4].T,r)for a,r in three.items()}
        print(z,E,F,T,flush=True)
        assert max(float(t['scaled'])for t in E.values())<1e-8
        assert max(float(t['scaled'])for t in T.values())<1e-25
        if n>=6:
            assert max(float(t['scaled'])for t in F.values())<(.002 if z=='0.95'else 2e-6)
        return dict(low_32=E,single=F,three_32=T)
def check(n):
    h=elementary(32)
    _,e=insertion(n)
    R=solve(n,e);assert R==table(n)
    X,W,_=solve_low(32)
    assert X==table(32,top=-2)
    for a,row in R.items():
        assert not add((1,add((1,row),top=-2)),(-1,table(n,top=-2)[a]),top=-2)
        assert all(k<=5+b for b,c,k,j in row)
    assert all(not add((1,v),(-1,table(0)[a]))for a,v in solve(0,insertion(0)[1]).items())
    support={a:{str(b):sorted({j for bb,c,k,j in v if b==bb})for b in POWERS}for a,v in R.items()}
    checked=sum(bool(p[i])for p in W.values()for i in range(n+2))
    d=dict(scope='Exact elementary and direct-RV checks. Numerical comparison to independent finite-angle GPL projections. No fitted rows.',
           nmax=n,low_max=32,elementary=h,W_low_nonzero=checked,constant_support=support,
           sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (CACHE,RES/'v20backpole_low.json.gz',WORDS)},
           angles={z:angles(z,n)for z in ['0.95','0.99']})
    (RES/'v20backpole_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('elementary,W rows',h,checked)
if __name__=='__main__':check(int(sys.argv[1])if len(sys.argv)>1 else 6)

