"""Full post-integration hypergeometric recurrence for RR group 625."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen import *
from flint import fmpq_mpoly_ctx as Context,fmpq_poly as Poly,fmpq_series as Series,ctx
from math import gcd
import sympy as sy
S=Context.get(('N','b'));N,b=S.gens()
def numerators(rows):
    ctx0=Context.get(('r','s','z','t','x','b')+tuple('q'+str(i)for i in range(10)))
    r,s,z,t,x,u,*xi=ctx0.gens()
    D,T,V=angular({2:r,3:s,4:ctx0.constant(1)},{13:z-t,15:t},xi)
    K=T+x*V
    R=r+s+1;E=r+s;D0=R+E*z
    @lru_cache(None)
    def f(a,d):
        w=(D,K)[a]
        for j in d:w=w.derivative(6+j)
        return ctx0.from_dict({e:q for e,q in w.terms()if not any(e[6:])})
    assert f(0,())==D0 and f(1,())==D0**2*(R+(E+x*R)*t)
    rho=2+u;eta=3+2*u
    terms=defaultdict(lambda:ctx0.constant(0))
    for color,deg,m,p,q in rows:
        assert color==2
        i,j=[a for a,k in enumerate(m)for _ in range(int(k))]
        w=Q(p,q)*u**deg*(z-t)*t
        terms[0,1]+=w*rho*f(0,(i,j))
        terms[0,2]+=w*rho*(rho-1)*f(0,(i,))*f(0,(j,))
        terms[1,1]-=w*rho*eta*(f(0,(i,))*f(1,(j,))+f(0,(j,))*f(1,(i,)))
        terms[1,0]-=w*eta*f(1,(i,j))
        terms[2,0]+=w*eta*(eta+1)*f(1,(i,))*f(1,(j,))
    out=defaultdict(lambda:S.constant(0))
    for (a,h),P in terms.items():
        for e,q in P.terms():
            i,j,v,w,m,u=map(int,e[:6])
            out[a,h,i,j,v,w,m]+=q*b**u
    return out
@lru_cache(None)
def factors(n,s,c):
    """Gamma(n*N+s*b+c)/Gamma(n*N+s*b+1)."""
    z=Counter();coeff=Q(1)
    for h in range(min(c,1),max(c,1)):
        d=gcd(n,s,h)
        if not d:raise ValueError(('zero factor',n,s,c))
        if next(k for k in (n,s,h)if k)<0:d=-d
        j=1 if c>1 else -1
        z[n//d,s//d,h//d]+=j;coeff*=Q(d)**j
    return z,coeff
def reduction(terms,cut):
    """N>=2 uses cut=2, N=0,1 use cut equal to N for the source shift."""
    buckets=defaultdict(lambda:S.constant(0));den=Counter();summands=0
    for (a,h,i,j,u,v,m),coeff in terms.items():
        if m>cut:continue
        c=3+a;d=4+2*a+h
        for l in range(u+1):
            # Slopes of c,d are 2,3. Shift all Gamma factors relative to constant 1.
            C=c+d-l-1;T=u+v-l+1;g=i+j-u-v;w=c+d-u-v-6
            U=[(0,3,d-l-1),(0,5,C-T),(0,1,w-g),(0,1,i+1),(0,1,j+1),
               (1,2,c-m),(-1,2,g+m)]
            L=[(0,3,d),(0,2,i+j+2),(0,2,c),(1,5,C-m),(-1,3,w+m)]
            # The h=n-m factorial in the Taylor denominator combines with Gamma(T+h).
            z=Counter();f=Q(comb(u,l)*factorial(l)*(-1)**m)
            for sign,group in ((1,U),(-1,L)):
                for r in group:
                    delta,v0=factors(*r);f*=v0**sign
                    if sign==1:z.update(delta)
                    else:z.subtract(delta)
            for j0 in range(1,T):z[1,0,j0-m]+=1
            z={r:val for r,val in z.items()if val}
            den|=Counter({r:-val for r,val in z.items()if val<0})
            buckets[tuple(sorted(z.items()))]+=coeff*f
            summands+=1
    return reduce_buckets(buckets,den,cut,summands)
def reduce_buckets(buckets,den,cut,summands):
    num=S.constant(0)
    poly=lambda r:r[0]*N+r[1]*b+r[2]
    for key,v in buckets.items():
        if not v:continue
        for r,t in (den+Counter(dict(key))).items():v*=poly(r)**t
        num+=v
    norm=prod((poly(r)**t for r,t in den.items()),start=S.constant(1))
    if cut is not None and cut<2:
        norm=norm.subs({'N':cut});num=num.subs({'N':cut})
    assert norm
    common=norm.gcd(num)
    num=num//common;norm=norm//common
    d=gcd(*(int(c.p)for c in num.coeffs()+norm.coeffs()))
    if d>1:num=num*Q(1,d);norm=norm*Q(1,d)
    return num,norm,summands
def eval_at(P,n):
    T=defaultdict(Q)
    for (i,j),c in P.terms():T[int(j)]+=c*n**int(i)
    return Poly([T[i]for i in range(max(T,default=0)+1)])
def series(A,B,upper=0):
    if not A:return {}
    i=next(j for j,q in enumerate(A.coeffs())if q);k=next(j for j,q in enumerate(B.coeffs())if q)
    if i-k>upper:return {}
    delta=upper+k-i+1;ctx.cap=max(ctx.cap,delta+2)
    f=Series(A.coeffs()[i:],prec=delta)/Series(B.coeffs()[k:],prec=delta)
    z=[sy.S.One]
    for n in range(1,delta):
        z.append(sy.expand(sum(((-1)**r*(3-3**r)*sy.zeta(r)*z[n-r]for r in range(2,n+1)),sy.S.Zero)/n))
    return {str(n+i-k):str(w)for n in range(delta)if(w:=sy.expand(sum(z[n-h]*sy.Rational(str(f[h]))for h in range(n+1))))}
def coefficients(table,n):
    # B_N=(-1)^N (1+2b)_N (-3b)_N / ((1+5b)_N (-2b)_N).
    # Gamma(1+2b-N)/Gamma(1+3b-N)=Gamma(1+2b)/Gamma(1+3b)*(-3b)_N/(-2b)_N.
    P,Q0=Poly([1]),Poly([1])
    for j in range(n+1):
        v,w,h=table[min(j,2)];q=eval_at(w,j)
        assert q
        yield series(P*eval_at(v,j),Q0*q)
        P*=-Poly([1+j,2])*Poly([j,-3])
        Q0*=Poly([1+j,5])*Poly([j,-2])
def reconstruct():
    import v20rhard_eval as E
    i,e,T=next(E.data([625]))
    assert e==(13,13,15,15)
    A=numerators(T)
    ans=[reduction(A,j)for j in range(3)]
    P,H,_=ans[2]
    a=24*b**2+25*b+8;d=6*b**2+9*b
    U=-3*(b+1)*(2*b+3)*(5*b+1)*(5*b+2)*(5*b+3)*(2*b+N+1)*(2*b+N+2)*(a*N-d)
    W=8*(2*b+1)**2*(3*b+2)*(N-2*b)*(N+1-2*b)*prod(N+5*b+j for j in range(1,6))
    assert P*W==H*U
    for j in (0,1):
        A0,B0,_=ans[j]
        assert A0*W.subs({'N':j})==B0*U.subs({'N':j})
    values=list(coefficients(ans,10))
    out=dict(id=i,ext=e,records=len(T),monomials=len(A),color='FAA',
             factors=[dict(index=min(g,2),numerator=str(P),denominator=str(H),summands=a)for g,(P,H,a)in enumerate(ans)],values=values)
    print(i,len(A),[(len(P),len(H),a)for P,H,a in ans],values[:4],flush=True)
    return out,T,ans
if __name__=='__main__':
    out,T,ans=reconstruct()
    save(results/'v20rhardgen625.json',out)
