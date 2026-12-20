"""Jointly small b and 2-alpha. Results in the physical y coordinate unless marked."""
from v20rjoin import COLORS,weights,res,json,exact,sp,fac,read,zero,hashlib
from collections import defaultdict
from functools import lru_cache
from v20backvv_high import high as VVhigh
import v20backuv as UV

t=sp.Symbol('t')
def ratio(t):return sp.Rational(str(t))
def val(v,c,m,j):
    return v.get((c,m,j),zero)
def level(v,c,k):
    return sp.expand(sum((q*m**(k-j)/fac(k-j)for (cc,m,j),q in v.items()if c==cc and j<=k),zero))
def parse(rows):
    a={(c,m,j):ratio(s)for c,m,j,s in rows}
    assert len(a)==len(rows)
    return a
def read_rr():
    d=read('backrr_join')
    assert d['complete']and d['projection1']==d['projection2']
    a=parse(d['projection1']['log_raw'])
    l=parse(read('backrr_lead')['log'])
    for key,x in l.items():a[key]=a.get(key,zero)+2*x
    return {-1:l,0:a}
def pack(v):
    return [[c,m,j,str(x)]for(c,m,j),x in sorted(v.items())if x]
def makeP(roots):return sp.Poly(sp.prod(t-i for i in roots),t)
def project(v,c,P):
    return sp.expand(sum((x*sp.diff(P.as_expr(),t,j).subs(t,m)for (cc,m,j),x in v.items()if cc==c),zero)/fac(P.degree()))
def project_T(X,c,P):
    return sp.expand(sum(P.nth(j)*fac(j)*X[c,j]for j in range(P.degree()+1))/fac(P.degree()))
@lru_cache(None)
def T(n,d=5):
    assert d in (4,5)
    U=UV.coefficient(n)
    v={};u={}
    for i,c in enumerate(COLORS):
        for j in range(d+1):
            k=j-d
            v[c,j]=ratio(VVhigh(n,k,c,j))if k>=-4 else zero
            if k>=-4:
                assert not any(U[k+4,i,j,1:])
                u[c,j]=ratio(U[k+4,i,j,0])
            else:u[c,j]=zero
    return {k:v[k]+u[k]for k in u}
def rapidity(n,d=5):
    k='lp'if n==-1 else 'nlp'
    h=read('backrad')['coefficients'];q=read('backrad_two')
    R={};V={}
    for c in COLORS:
        a=h[c]['lp']if n==-1 else h[c]['nlp']
        z,t=sp.symbols('b t')
        R[c,3,3]=exact(a).series(z,0,6-d).removeO().expand().coeff(z,5-d)
        R[c,3,2]=ratio(q[c][k][5-d])
    for m in (2,3):
        b=read('backrad_rvtop'+str(m))
        for c in COLORS:V[c,m,2]=ratio(b[c][k][5-d])
    return R,V
@lru_cache(None)
def elementary():
    # Upper logarithms from the exact negative poles at fixed physical angle.
    a=read('hardpole_exact')['elementary'];z=sp.Symbol('z');D,L,M=sp.symbols('D L M')
    out={}
    # b^-4 has one log and b^-3 has two. Li2(z) = zeta(2) + O(y log y).
    for n in (-1,0):
        basis={}
        for kind,u in a['basis'].items():
            r=exact(u).subs({L:0,D:0})
            k=2 if kind in ('g','h')else 1
            g=sp.cancel(r.coeff(M,k)*(1-z))
            basis[sp.Symbol(kind)]=g.subs(z,1) if n==-1 else -sp.diff(g,z).subs(z,1)
        for cut,cols in a['cuts'].items():
            for c,v in zip(COLORS,cols):
                for j,p in enumerate(v,1):
                    d=exact(p).subs({k:t if str(k)in (('q','t')if j==1 else ('g','h'))else 0 for k,t in basis.items()})
                    out[n,cut,c,j]=sp.expand(d)
    return out
def verify_rr():
    rr=read_rr();out={};E=elementary()
    for n in (-1,0):
        R,V=rapidity(n)
        a=rr[n];z=T(n)
        assert all(val(a,*i)==u for i,u in R.items())
        for c in COLORS:
            assert level(a,c,0)==0
            for j in (1,2):
                assert level(a,c,j)==E[n,'RR',c,j],(n,c,j,level(a,c,j),E[n,'RR',c,j])
                assert z[c,j]==E[n,'UV',c,j]+E[n,'VV',c,j]
        out[n]=dict(log=pack(a),expanded={c:[str(level(a,c,j))for j in range(6)]for c in COLORS})
    return out
def make_predictions():
    """A conditional calculation: assume no unseen fast RV slopes attain degree -5.
    This is only an internal forecast. The direct RV calculation is separate."""
    rr=read_rr();prediction={}
    P=makeP([1,2,2,3,3]);extra=makeP([1,3,3,3,3])
    slots=[(1,0),(2,0),(2,1),(3,0),(3,1)]
    M=sp.Matrix([[sp.Rational(m**(k-j),fac(k-j)) if k>=j else 0 for m,j in slots] for k in range(5)])
    inv=M.inv()
    for n in (-1,0):
        R,V=rapidity(n)
        u=T(n);out={}
        for c in COLORS:
            b=sp.Matrix([-u[c,k]-level(rr[n],c,k)-level(V,c,k)for k in range(5)])
            for (m,j),t0 in zip(slots,inv*b):V[c,m,j]=t0
            if n==-1:assert not V[c,1,0]
            d=u[c,5]+level(rr[n],c,5)+level(V,c,5)
            assert d==project_T(u,c,P)+project(R,c,P)+project(V,c,P)
            assert d==project_T(u,c,extra)+project(V,c,extra)
            if n==-1:assert d==exact(read('closed')['colors'][c]['distribution']['back'][5])
            out[c]=str(d)
        prediction[str(n)]=dict(RV=pack(V),high=out,nf5=str(sum(x*ratio(out[c])for x,c in zip(weights,COLORS))))
    return prediction
if __name__=='__main__':
    print(verify_rr()[0]['expanded'])
    print(make_predictions())
