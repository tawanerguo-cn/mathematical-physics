"""Pinches of the E containing 7 pentagons at NLP. Same reversed detector convention as v20jpent_full."""
from v20jpent_full import *
from v20rmv_scalar import rows as raw_rows
from v20input import results
from collections import Counter
import json
F=p+q+f;S=x+y+r
colors=('FFF','FFA','FAA','FAf')
@lru_cache(None)
def numerator():
    T=defaultdict(lambda:const(0))
    for c,E,N,l,P in raw_rows():
        if N!=(0,1,3,7,15) or 7 not in E:continue
        assert set(E)<={3,5,6,7} and E.count(7)==1
        W=ctx.from_dict({(a[0],a[1],a[3],a[2],a[4],a[5],*(0,)*8,*a[6:]):Q(t)for a,t in P})
        T[c,l]+=W*p**(2-E.count(3))*q**(1-E.count(5))*f**(2-E.count(6))
    assert len(T)==8
    return T
@lru_cache(None)
def division(c,l):
    A=numerator()[c,l]
    at=[const(0),const(0),-p,-q-f,-S]
    R0=A;pieces=[]
    for j,Y in enumerate(k):
        B=substitute(R0,{14+j:at[j]})
        a,t=divmod(R0-B,Y-at[j])
        assert not t
        R0=B;pieces.append(a)
    C=[a-b0 for a,b0 in zip(pieces,pieces[1:4]+[0,0])]
    U,V,W,Y,Z=k
    Ds=(U,U+V,U+V+W+p,U+V+W+Y+F,Z+S)
    assert R0+sum(a*h for a,h in zip(C,Ds))==A
    res=substitute(R0,{2:-p-q})
    B,t=divmod(res,p**2*q)
    assert not t
    W,t=divmod(R0-res,F)
    assert not t
    return C,W,B
def inp(A,den):
    M=defaultdict(R)
    for ex,w in A.terms():
        assert not any(ex[14:19])
        h=tuple(int(x)-y for x,y in zip(ex[:9],den))
        M[h,tuple(map(int,ex[9:13])),int(ex[13])]+=R(w)*(4+2*b)**int(ex[19])
    return {k:v for k,v in M.items()if v}
den=(2,1,2,0,0,0,0,0,0)
@lru_cache(None)
def gaussian_rows(c,i,l,squared=False):
    if squared:
        assert l==0 and i==3
        P=-numerator()[c,l]
    else:P=division(c,l)[0][i]
    n=4-int(i!=4)
    a0=[const(0)if h==i else y for h,y in enumerate(al)]
    L=[sum(a0[j:])for j in (1,2,3)]+[tau if i!=4 else const(0)]
    if i==0:L[0]=const(1)
    E={(0,1):p,(0,2):q,(1,2):f,(0,3):x,(1,3):y,(2,3):r}
    A0=sum(t*L[u]*L[v]for (u,v),t in E.items())
    A1=[-sum(t*L[u+v-i]for (u,v),t in E.items()if i in (u,v))for i in range(4)]
    repl={14+j:z for j,z in enumerate((A0,*A1))}
    D=defaultdict(R);j=0
    while P:
        T=substitute(P,repl)
        for (pw,nu,eta),val in inp(T,den).items():
            if i!=4:nu=nu[:i]+nu[i+1:]
            else:assert not eta
            d0=n-2-j-eta
            eta+=int(squared)
            D[pw,nu,eta,d0]+=val*factorial(eta)
        t=P.derivative(14)
        H=t*d/2+t.derivative(14)*k[0]+sum(t.derivative(15+u)*k[1+u]for u in range(4))
        H+=sum(t*P.derivative(15+u).derivative(15+v)for (u,v),t in E.items())
        P=H/(j+1);j+=1
    return {k:v for k,v in D.items()if v}

def incr(pw,i,t):
    return pw[:i]+(pw[i]+t,)+pw[i+1:]
def factors(det,l):
    i,j=((1,2),(0,2),(0,1))[det]
    base=tuple(-int(a==2-det)for a in range(3))+tuple(int(a in (i,j))for a in range(3))+(0,0,0)
    if l==1:
        yield base,R(1);return
    yield base,-6-8*b
    for a,(u0,u1)in enumerate(((0,1),(0,2),(1,2))):
        for t in (u0,u1):
            if t in (i,j):yield incr(incr(base,3+t,-1),a,1),2+3*b
@lru_cache(None)
def maximal(c,det,tail=False):
    T=defaultdict(R)
    for l in (0,1):
        C,W,B=division(c,l)
        D=inp(W,den)if tail else inp(B,(0,0,2,0,0,0,0,0,0))
        for (pw,nu,tau),q0 in D.items():
            for sh,w in factors(det,l):T[add(pw,sh)]+=q0*w
    return {k:v for k,v in T.items()if v}
@lru_cache(None)
def prim(c,det):
    X=5 if det==1 else 0;J=4 if det==1 else 1
    sig=(1,4,-2)[det]
    T=defaultdict(R)
    for pw,val in maximal(c,det).items():
        assert pw[J]>=0,(c,det,pw)
        for j0 in range(pw[J]+1):
            ex=list(pw);ex[X]+=j0;ex[J]=0;t=pw[J]-j0
            v0=val*comb(pw[J],j0)*(-1)**j0/(ex[X]+sig*b+int(det==1))
            if det==1:T[incr(tuple(ex),6,t)]+=v0
            else:
                for j in range(t+1):T[incr(tuple(ex),2,j)]+=v0*comb(t,j)*(-1)**j
    return {k:v for k,v in T.items()if v}
@lru_cache(None)
def fullterms(c,i,det):
    T=defaultdict(R)
    for l in (0,1):
        for (pw,nu,eta,A),val in gaussian_rows(c,i,l).items():
            for sh,w in factors(det,l):
                T[add(pw,sh)+(0,),nu,eta,A]+=val*w
    if i==3:
        for (pw,nu,eta,A),val in gaussian_rows(c,i,0,True).items():
            for sh,w in factors(det,1):
                T[add(pw,sh)+(0,),nu,eta,A]+=val*w
    for pw,q0 in prim(c,det).items():
        for sh,nu,w in src(i,det):
            T[add(pw+(0,),sh),nu,0,2]+=q0*w
    return tuple((*k0,v)for k0,v in T.items()if v)
def check():
    for c in colors:
        for det in range(3):
            print(c,det,len(maximal(c,det)),len(prim(c,det)),len(maximal(c,det,True)),flush=True)
            for i in range(5):
                T=fullterms(c,i,det)
                print(i,len(T),Counter((A,eta,pw[-1])for pw,nu,eta,A,val in T),flush=True)
if __name__=='__main__':check()

