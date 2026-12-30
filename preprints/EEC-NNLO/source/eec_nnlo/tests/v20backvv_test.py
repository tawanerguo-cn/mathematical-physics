"""Independent elementary and direct GPL checks of the VV y-series."""
from v20rfseven_guard import install
if __name__=='__main__':install(950)
from v20backvv import *
from flint import ctx,arb
import sympy as s
import v20vv as vv
def elementary(N):
    T=json.loads((RES/'v20hardpole_exact.json').read_text(encoding='utf8'))['elementary']
    z,y,L,M,D,Z=s.symbols('z y L M D Z')
    base={s.Symbol(k):s.sympify(v)for k,v in T['basis'].items()}
    n=N+2
    rows=table(N)
    X=P([0]+[Q(-1,j)for j in range(1,n)])
    U=P([0]+[Q(1,j*j)for j in range(1,n)])
    count=0
    for c,w in zip(COLORS,T['cuts']['VV']):
        for b,v in zip((-4,-3),w):
            # log z=L, log(1-z)=M, Li2(z)=zeta2-L*M-Li2(y)
            A=s.cancel(z**5*(1-z)*s.sympify(v).xreplace(base))
            R=s.Poly(A.subs(z,1-y).subs(D,Z-L*M-D),y,L,M,D,Z,domain=s.QQ)
            g=defaultdict(P)
            for (i,h,k,j,d),t in R.terms():
                g[k,d]+=X.pow_trunc(h,n).mul_low(U.pow_trunc(j,n),n).left_shift(i)*Q(int(t.p),int(t.q))
            for k in range(6):
                for d in range(6):
                    t=rows.get((b,c,k,d),P()).mul_low(P([1,-1])**5,n)
                    assert t==g[k,d].truncate(n),(c,b,k,d)
                    count+=n
    return count
def fmt(a):return a.mid().str(12,radius=False)
def numeric(z):
    a=vv.enclose(z,35)
    t=[]
    for n in (32,96,192):
        X=enclose(z,n,80,True)
        assert all(q.overlaps(g)for q,g in zip(a.flat,X['total'].flat)),z
        e=max(abs(u)for u in (X['sum']-a).flat)
        B=max(X['tail'].flat)
        t.append(dict(n=n,abs_max=fmt(e),tail_max=fmt(B),overlaps=35))
    print(z,t[-1],flush=True)
    return t
def run():
    count=elementary(192)
    print('elementary',count,flush=True)
    X=generate(8)
    assert all(a==table(8)[k]for k,a in X.items())
    with ctx.workdps(88):
        r={z:numeric(z)for z in ('0.5','0.75','0.93','0.9999')}
    t={str(i):{k:[[[str(x)for x in row]for row in coefficient(i,j,k)]for j in POWERS]
                 for k in COLORS}for i in (-1,0,1)}
    d=dict(sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (WORDS,CACHE)},elementary=count,
       points=r,colors=COLORS,basis=BASIS,powers=POWERS,coefficients=t)
    (RES/'v20backvv_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
