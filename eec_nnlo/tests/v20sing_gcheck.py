from v20sing_gsolve import *
from v20sing_g import vletters,logf
from v20four_k import unpack
from flint import arb as R
from mpmath import mp
from singlet_born import Gs
from functools import lru_cache
def rval(F,t,k,z):
    def poly(X):
        return sum((int(c.p)*t**i*k**j*z**l/int(c.q)for (i,j,l,*_),c in X.terms()),R(0))
    return poly(F.num)/poly(F.den)
def angular(t,k,z):
    d=load('angular')
    V=g_values({i:rval(v,t,k,z)for i,v in enumerate(vletters)},[s[2]for s,p,b in d],ctx.cap)
    L=[rval(h,t,k,z).log()for h in logf]
    beta=C(0)
    for (ll,c,w),p,b in d:
        h=C(rval(unpack(p,b),t,k,z)*R(2).zeta()**c)
        for l in ll:h*=L[l]
        beta+=h*V[tuple(w)]
    return beta
def condition(t,k,z):
    # Direct integration on an azimuthal circle, retaining the full two hemispheres.
    X=(1-k)/(1-z*k);q=z*X*k;x=t*X;y=t*k;g=z*x*y
    A=x-g;B=y-g;m=1-x-y+g;Z=m*g/(A*B)
    pre=t*(1-q)*(x*y)**2/(4*(1-z*k))
    ell=mp.log(A/m)
    def f(u):
        v0=u+Z-2*u*Z;w=2*mp.sqrt(u*(1-u)*Z*(1-Z))
        def half(u,v):
            b=A*u;c=A-b;d=B*v;e=B-d
            from singlet_born import numerator
            return (numerator(g,b,c,d,e,m)/(A+m)-numerator(g,d,e,b,c,m)/(B+m))/(g*m)
        def av(u,v):
            pole=-(g+A*u)/B
            l=half(u,pole)
            # The remainder is linear after division by H.
            return (half(u,v)-l)/(g+A*u+B*v)+l/mp.sqrt((g+A*u+B*v)**2-(B*w)**2)
        return (av(u,v0)-av(1-u,1-v0))*(ell*mp.log(u)-mp.polylog(2,1-u))
    return pre*mp.quad(f,[0,.5,1])
def check():
    mp.dps=51;ctx.dps=80;ctx.cap=110
    rows=[]
    for T,K,V in [('0.32','0.4','0.5'),('0.7','0.4','0.5'),('0.93','0.31','0.37')]:
        a=angular(*map(R,(T,K,V)))
        v=condition(*map(mp.mpf,(T,K,V)))
        b=mp.mpf(a.real.mid().str(50,radius=False))
        print(T,K,V,mp.nstr(v,19),mp.nstr(b,19),mp.nstr(abs(v-b),5),flush=True)
        rows.append(dict(t=T,k=K,z=V,direct=str(v),gpl=str(b),diff=float(abs(v-b))))
    return rows
if __name__=='__main__':
    rows=check()
    assert len(rows)==3 and max(r['diff']for r in rows)<1e-30
    (root/'results/v20sing_gcheck.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf-8')

