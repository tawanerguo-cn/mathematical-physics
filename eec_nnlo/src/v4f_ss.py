"""Bare secondary-pair CDR O(eps) tree via rational Hermite reduction and GPLs."""
import sympy as s
from functools import lru_cache
import json
from pathlib import Path
import mpmath as mp
OUT=Path(__file__).resolve().parents[1]/'results'/'v4f_ss.json'
K,r,z,v,D,L,N,Q=s.symbols('K r z v D L N Q')
# D=Li2(w), L=-log w, N=log(1-w), Q=Zeta2
w=(1-r)/(1+r);d=(1-r*r)/4
H2=r*r+z-1
def angular():
    u=K**2*d;S=1-K+u;h2=H2/z
    rho=(1-2*K*d)/r**2
    var=2*S*u*(1-h2/r**2)*(v-d)/r**2
    xy=K**2*h2*(s.Rational(1,4)-(s.Rational(1,4)-v)*rho**2)-var
    diff=(h2*(rho-1)**2*(s.Rational(1,4)-v)+var/K**2)/v**2
    h=(v-d)*(1-2*v)/v**2
    Z0=(h+(2*(2+u)*S+K**2*h2-2*xy)/(K**2*v)-diff/u)/2
    Z1=-h-1-(u*(S-1)+xy)/(K**2*v)+var/(K**2*v)-var/(2*K**2*u*v**2)
    def avg(Z,x0,x1,x2):
        p=s.Poly(s.cancel(Z*v*v),v)
        assert p.degree()<=2
        return p.nth(2)*x0+2*(p.nth(1)+2*p.nth(0))*x1+2*p.nth(0)*x2
    a=[avg(t,1,L/r,1/d) for t in (Z0,Z1)]
    a[1]+=avg(Z0,2,(2*(Q+L*N-D)+L*L/2)/r,L/(d*r))
    return [s.Poly(s.cancel(K**3*p),K) for p in a]
def radial():
    p,q=angular()
    assert p.degree()==q.degree()==5 and p.nth(0)==q.nth(0)==0
    raw=0
    for n in range(2,7):
        g=-N+(N+sum(w**j/j for j in range(1,n+1)))/w**n
        raw+=(2/(1+r))**n/n*(q.nth(n-1)+p.nth(n-1)*(2*L+s.Rational(4,n)+s.harmonic(n)+g))
    return s.Poly(s.cancel(raw*d*r/(2*z**2)),L,N,D,Q)
def hermite(R):
    # use local Laurent coefficients; subtract one derivative per higher pole
    part=s.apart(s.cancel(R),r)
    f=0
    poles={}
    for a in (-1,0,1):
        den=s.fraction(s.cancel(R))[1]
        if den.subs(r,a)!=0:mult=0
        else:
            mult=1
            while s.diff(den,r,mult).subs(r,a)==0:mult+=1
        for j in range(mult-1,0,-1):
            c=part.expand().coeff(r,-j-1) if a==0 else part.coeff((r-a)**(-j-1))
            q=s.factor(-c/(j*(a*a+z-1)))
            f+=q/(r-a)**j
            part=part-c/(r-a)**(j+1)-q*a*(1-2*j)/(r-a)**j-q*(1-j)/(r-a)**(j-1)
            part=s.apart(s.cancel(part),r)
        poles[a]=s.factor(s.cancel(part*(r-a)).subs(r,a))
    const=s.factor(s.cancel(part-sum(poles[a]/(r-a) for a in poles)))
    assert not const.has(r)
    assert s.cancel(R-H2*s.diff(f,r)-r*f-part)==0
    return f,[const,poles[-1],poles[1],poles[0]]
def generate():
    a=radial()
    pairs={}
    for name,basis in [('D',D),('LN',L*N),('LL',L*L),('Q',Q),('N',N),('L',L),('1',s.Integer(1))]:
        q=a.coeff_monomial(basis)
        f,rr=hermite(q)
        df=s.diff(basis,L)*2/(1-r**2)+s.diff(basis,N)/(r*(1+r))+s.diff(basis,D)*N*2/(1-r**2)
        a-=s.Poly(q*basis+H2*f*df,L,N,D,Q)
        pairs[name]={'f':str(s.factor(f)),'coef':list(map(str,rr))}
        print(name,pairs[name],flush=True)
    assert a.is_zero
    OUT.write_text(json.dumps(pairs,indent=2)+'\n')
if __name__=='__main__':generate()

@lru_cache(1)
def compiled():
    return {k:s.lambdify(z,[s.sympify(v) for v in row['coef']],'mpmath')
            for k,row in json.loads(OUT.read_text()).items()}
def endpoint(x,ell):
    return ((1044*x-2077)/360+(289*x-1528)/450*ell
            -(2*x+11)*(ell**2/12+mp.zeta(2)/15))/x**4
def integrate(x,n):
    q=mp.sqrt(x);c=mp.sqrt(1-x);p=1+q;top=p/(p+c)
    # u=(1+q-r-H)/(2q), GPL letters 0,1,p/(2q),p/q,1/q,(p+-ic)/(2q).
    ell=mp.log(p/x)
    dL={p/q:1,1/q:1,0:-1,1:-1}
    dN={(p+1j*c)/(2*q):1,(p-1j*c)/(2*q):1,p/q:-1,1/q:-1}
    coeff={k:f(x) for k,f in compiled().items()}
    begin=mp.mpf(0)
    # Laurent constants in log u. The antiderivative has zero log^0 at u=0.
    v={'1':[1],'Q':[mp.zeta(2)],'L':[ell,-1],'N':[0],
       'LL':[ell**2,-2*ell,1],'LN':[0],'D':[0],'sum':[0]}
    for key in v:v[key]=list(map(mp.mpf,v[key]))
    while begin<top:
        step=min(top-begin,(1-begin)/2)
        arr={}
        def primitive(name,rhs):
            # rhs triples (source,letter,coefficient). Integrate all terms before
            # solving (m+d/dlog u) p_m. Only the first step needs logarithms.
            initial=v[name]
            pmax=max(len(initial),max(len(arr[a][0]) for a,_,_ in rhs))
            pol=[initial+[mp.mpf(0)]*(pmax-len(initial))]
            terms=[]
            for source,a,b in rhs:
                if not b:continue
                t=None if begin==a else step/(a-begin)
                terms.append((arr[source],t,b,[0]*pmax))
            for m in range(1,n+1):
                g=[0]*pmax
                for y,t,b,prev in terms:
                    if t is None:
                        for j,w in enumerate(y[m]):g[j]+=b*w
                    else:
                        for j,w in enumerate(y[m-1]):
                            prev[j]=t*(prev[j]-w)
                            g[j]+=b*prev[j]
                for j in reversed(range(pmax)):
                    g[j]=(g[j]-(0 if j+1==pmax else (j+1)*g[j+1]))/m
                pol.append(g)
            arr[name]=pol
        for key in ('1','Q'):
            arr[key]=[v[key]]+[[0]]*n
        def letters(a,b,k=1):return [(a,t,k*c0) for t,c0 in b.items()]
        primitive('L',letters('1',dL))
        primitive('N',letters('1',dN))
        primitive('LL',letters('L',dL,2))
        primitive('D',letters('N',dL))
        primitive('LN',letters('N',dL)+letters('L',dN))
        rhs=[]
        for key,(a,b,m,d0) in coeff.items():
            assert d0==0
            rhs.extend([(key,p/(2*q),a),(key,1/q,b/q),(key,p/q,-b/q),(key,0,m/q),(key,1,-m/q)])
        primitive('sum',rhs)
        if begin==0:
            # The logarithmic polynomial at u=0 is fixed by the two surviving residues.
            m1=coeff['1'][2]/q;ml=coeff['L'][2]/q
            arr['sum'][0]=[0,m1+ml*ell,-ml/2]
        log=mp.log(step)
        v={k:[mp.fsum(sum(b*log**j for j,b in enumerate(t)) for t in series)] for k,series in arr.items()}
        if step==top-begin:break
        begin+=step
    val=endpoint(x,ell)-v['sum'][0]/q
    if abs(mp.im(val))>mp.sqrt(mp.eps)*(1+abs(val)):raise ArithmeticError('imaginary SS residual')
    return mp.re(val)
def closed(z):
    from nlo_ss import components
    with mp.extradps((len(z) if isinstance(z,str) else 0)+8):
        x=mp.mpf(z)
        if not 0<x<1:raise ValueError('open interval')
        with mp.extradps(10+int(-6*mp.log10(x)-2*mp.log10(1-x))):
            b,c=components(x)
            n=int(mp.ceil((mp.mp.dps+5)*mp.log(10,2)))
            t1=integrate(x,n)+mp.log(x/(1-x))*b
            v0=c-4*t1/3
    return tuple(+u for u in (b,t1,-4*b/3,v0))
