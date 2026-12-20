"""All-N projections onto the old Istar and J7 U,Z masters, modulo pinches."""
from functools import lru_cache
from pathlib import Path
import json
import sympy as sy
from v20rfamix_cut import cut,inputs

x,r,s,u,b,reg,v=sy.symbols('x r s u b reg v')
colors=(0,1,2,4)
ROOT=Path(__file__).resolve().parents[1]

def expr(P):
    return sum((sy.Rational(str(z))*sy.prod(a**int(k)for a,k in zip((x,r,s,u,b),m))
                for m,z in P.terms()),sy.S.Zero)
def poly_monomials(P,var):
    ans={}
    for t in sy.Add.make_args(P.expand()):
        if not t:continue
        deg=int(t.as_powers_dict().get(var,0))
        a=t/var**deg
        assert a.free_symbols<={b},(P,a)
        ans[deg]=ans.get(deg,0)+a
    return {d:sy.factor(a)for d,a in ans.items()if a}

@lru_cache(None)
def sources(c):
    if c not in colors:raise ValueError(c)
    S={};Psi={};J=[]
    for j in (2,3):
        for i in range(2):
            ps,ds=cut(j,c,i,'s')
            amp=sy.cancel(s*expr(ps)/expr(ds)/(x*(1+x+r)))
            shape=sy.cancel(amp*((r/x)**i if j==2 else 1))
            S[j,i]=poly_monomials(shape,u)
            assert set(S[j,i])<=set(range(-1,3))
            p,d=cut(j,c,i,'J')
            core=sy.cancel(expr(p)/expr(d)/s/((-x/(1-x))**i))
            if j==3:
                g=sy.cancel(core/(1+(1-x)*u+s*(1+u)**i))
                assert g.free_symbols<={b}
                J.append(g)
            else:
                poly=sy.cancel(core/(b*x)).subs(u,v-1)
                Psi[i]=poly_monomials(poly,v)
                assert set(Psi[i])<={0,1,2}
    assert J[0]==J[1]
    return S,J[0],Psi

def choose(z,n):
    if n<0:return sy.S.Zero
    return sy.rf(z-n+1,n)/sy.factorial(n)
def alpha(n,c,rho=reg):
    """All-N projection of the s^-1 sector onto Istar."""
    if n<0:raise ValueError(n)
    S,_,_=sources(c)
    z=1+n+3*b-rho
    value=0
    for j in (2,3):
        k=n+j-3
        if k<0:continue
        value+=choose(z,k)*sum(h*sy.Integer(-1)**m*sy.rf(2*b-1,m)*sy.rf(b,k)/
                    sy.rf(3*b-1,m+k)for m,h in S[j,0].items())
    return sy.cancel(value*sy.rf(2+3*b-2*rho,n)/sy.rf(5+7*b-2*rho,n))
def angular(n,i,rho):
    p=-4-n-7*b+2*rho
    L=p+b
    a=1+3*b
    t=b-1 if not i else -p
    return p,L,a,t
def jet(n,c,i,rho=reg):
    """Coefficient of U0 or Z0, each containing an explicit b."""
    if i not in (0,1)or n<0:raise ValueError((n,i))
    _,C,Psi=sources(c)
    p,L,a,t=angular(n,i,rho)
    def D(m):
        return sy.rf(L+t+a+2,m)/sy.rf(L+t+b+1,m)
    z=1+n+3*b-rho
    body=C*choose(z,n)*D((1-i)*n)
    if n:
        extra=sum(w*(L+t+b+m+(1-i)*(n-1))*D(m+(1-i)*(n-1))
                  for m,w in Psi[i].items())
        body-=choose(z,n-1)*(a+1)*extra/(a+2-b)
    factor=sy.rf(2+3*b-2*rho,n)/sy.rf(4+7*b-2*rho,n)
    if not i:factor*=sy.rf(5+4*b-2*rho,n)/sy.rf(3+2*b-2*rho,n)
    return sy.cancel(b*body*factor/p)

def coefficients(n,c,rho=sy.S.Zero):
    return {'Istar':alpha(n,c,rho),'U':jet(n,c,0,rho),'Z':jet(n,c,1,rho)}
def export():
    data={}
    for c in colors:
        S,C,Psi=sources(c)
        d={f'{j},{i}':{k:str(v)for k,v in vals.items()}for (j,i),vals in S.items()}
        p={i:{k:str(v)for k,v in vals.items()}for i,vals in Psi.items()}
        q={n:{k:str(sy.factor(v))for k,v in coefficients(n,c,reg).items()}for n in (0,1)}
        data[c]=dict(S=d,C=str(C),Psi=p,projection=q)
    (ROOT/'results'/'v20rfamix_sources.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    if '--export'in sys.argv:export()
    for n in (int(t)for t in sys.argv[1:]if t!='--export'):
        for c in colors:print(n,c,{k:sy.factor(q)for k,q in coefficients(n,c).items()},flush=True)
