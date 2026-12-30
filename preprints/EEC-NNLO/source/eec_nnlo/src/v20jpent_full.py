"""Full N=(0,1,3,7,15) inverse propagator reduction for the primary three color sectors."""
from functools import lru_cache
from collections import defaultdict,Counter
from math import comb,prod,factorial
from flint import fmpq_mpoly_ctx as Ctx,fmpq as Q
import sympy as sp
from v20rvjet_scalar import rows
from v20rvjet_rat import b,R
import v20jpent_boxinput as fa
ctx=Ctx.get(tuple("p q f x y r v w z a0 a1 a2 a3 tau l h0 h1 h2 h3 d".split()))
p,q,f,x,y,r,v,w,z,*aux=ctx.gens()
al=aux[:4];tau=aux[4];k=aux[5:10];d=aux[10]
def const(a):return ctx.constant(a)
def mono(i,j=1):
    a=[0]*20;a[i]=j;return ctx.from_dict({tuple(a):Q(1)})
@lru_cache(None)
def raws():
    D={}
    for c,E,N,P in rows():
        if c not in ('FAA','FFA','FFF')or N!=(0,1,3,7,15):continue
        D[c,E]=ctx.from_dict({(a[0],a[1],a[3],a[2],a[4],a[5],*(0,)*8,*a[6:]):Q(t)for a,t in P})
    return D
def families():return tuple(raws())
def substitute(P,D):
    return P.compose(*(D.get(i,x)for i,x in enumerate(ctx.gens())))
@lru_cache(None)
def split(c,E):
    # The original d variable is left formal here. Projective gauges are not imposed until after division.
    raw=raws()[c,E]
    at=[const(0),const(0),-p,-q-f,-x-y-r]
    terms=[]
    for j,Y in enumerate(k):
        new=substitute(raw,{j+14:at[j]})
        a,o=divmod(raw-new,Y-at[j]);assert not o
        raw=new;terms.append(a)
    out=[a-b0 for a,b0 in zip(terms,terms[1:4]+[0,0])]
    return raw,out
def yields(E,V):
    d0=[E.count(i)for i in (3,5,6,9,10,12,14,13,11)]
    D=defaultdict(lambda:R(0))
    for exp,w0 in V.terms():
        pw=tuple(i-j for i,j in zip(exp[:9],d0))
        assert not any(exp[14:19])
        D[pw,tuple(exp[9:13]),int(exp[13])]+=R(w0)*(4+2*b)**int(exp[19])
    return [(pw,nu,eta,q0)for (pw,nu,eta),q0 in D.items()if q0]
@lru_cache(None)
def gaussian(c,E,i):
    a=split(c,E)[1][i]
    P,Q0,D= (sum(al[j:]) for j in (1,2,3))
    if i==0:P=const(1)
    tr=const(0)
    for l,m,a0 in [(1,2,p),(1,3,q),(2,3,f),(1,4,x),(2,4,y),(3,4,r)]:
        tr+=a.derivative(14+l).derivative(14+m)*a0
    assert not a.derivative(14) and not any(tr.derivative(j)for j in range(14,19))
    t=tau if i!=4 else const(0)
    vals=[-p*Q0-q*D-x*t,-p*P-f*D-y*t,-q*P-f*Q0-r*t,-x*P-y*Q0-r*D]
    value=substitute(a,{15+j:v for j,v in enumerate(vals)})
    out=[]
    for m,Z in enumerate((value,tr)):
        if i!=4:Z=substitute(Z,{9+i:const(0)})
        for pw,nu,eta,u in yields(E,Z):
            if i!=4:nu=nu[:i]+nu[i+1:]
            out.append((pw+(0,),nu,eta,m,u*factorial(eta)))
    return out
def add(A,B):return tuple(i+j for i,j in zip(A,B))
@lru_cache(None)
def primitive(c,E,det):
    raw=split(c,E)[0]
    # X-derivative acts on powers p or r; keep other coordinates fixed.
    X=5 if det==1 else 0;J=4 if det==1 else 1
    sig=(1,4,-2)[det]
    reduced=defaultdict(R);remainder=defaultdict(R)
    for pw,nu,eta,val in yields(E,raw):
        if det==1 and min(pw[7:])<0:
            remainder[pw]+=val;continue
        ex=list(pw);n=ex[X];m=ex[J]
        if m==-1:
            if n<0:
                remainder[pw]+=val;continue
            # X^n/(c-X)=c^n/(c-X)-sum_{j<n} X^j c^{n-j-1}.
            flag=[(j,n-j-1,-1)for j in range(n)]
            if det==1:
                ex[6]+=n;ex[X]=0;remainder[tuple(ex)]+=val;ex[6]-=n
            else:
                for j in range(n+1):
                    ex[X]=0;ex[2]+=j;remainder[tuple(ex)]+=val*comb(n,j)*(-1)**j;ex[2]-=j
        else:
            assert m>=0
            flag=[(n+j,m-j,comb(m,j)*(-1)**j)for j in range(m+1)]
        for j,q0,scale in flag:
            v=val*scale/(j+sig*b+int(det==1));ex[X]=j;ex[J]=0
            if det==1:
                ex[6]+=q0;reduced[tuple(ex)]+=v;ex[6]-=q0
            else:
                for k0 in range(q0+1):
                    ex[2]+=k0;reduced[tuple(ex)]+=v*comb(q0,k0)*(-1)**k0;ex[2]-=k0
    return tuple({k:v for k,v in item.items()if v}for item in (reduced,remainder))
@lru_cache(None)
def src(i,det):
    B,Y=fa.source(det)
    z=B if i==4 else Y[i]
    out=[]
    for ex,c in sp.Poly(z,fa.p,fa.q,fa.f,fa.x,fa.y,fa.r,fa.v,*fa.al).terms():
        nu=ex[7:]
        if i!=4:nu=nu[:i]+nu[i+1:]
        coeff=-R(c)
        if i==4:coeff*=1-2*b
        out.append((tuple(ex[:7])+(0,0,1),nu,coeff))
    return out
def fullterms(color,E,i,det):
    # Returns (powers,nu,eta,A0,coeff). The explicit A0 includes all possible tensor contractions.
    direct=gaussian(color,E,i)
    for pw,nu,eta,m,v in direct:yield pw,nu,eta,(2 if i==4 else 1)-eta-m,v
    P=primitive(color,E,det)[0]
    D=defaultdict(R)
    for p0,coef in P.items():
        for shift,nu,v in src(i,det):D[add(p0+(0,),shift),nu]+=coef*v
    for (pw,nu),v in D.items():
        if v:yield pw,nu,0,2,v
def fullbox(color,E,det):
    for pw,nu,eta,A,v in fullterms(color,E,4,det):
        assert not eta
        yield A,nu,pw,v
if __name__=='__main__':
    for c,E in families():
        counts=[len(primitive(c,E,j)[1])for j in range(3)]
        print(c,E,counts,[sum(1 for pw,nu,eta,m,w0 in gaussian(c,E,i)if m)for i in range(5)],flush=True)

