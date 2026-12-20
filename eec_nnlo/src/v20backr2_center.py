"""Rapidity overlap with both spectators soft.
Reduce X,Y,A=Y+r X,C=(1+r)A-r in the presence of a logarithm. This is
also the only face where the order of the two energy finite parts matters.
"""
from v20rfguard import guard
if __name__=='__main__':guard(860)
from v20backr2_gamma import *
from v20rayform import Mat,ring,Set,facts,Stage,zero,eye,deg,coefficients,fkey,pp as polyof
from v20raypush import forward
from v20r00 import mzv
from v20rfringnat import finish
from v20rvjet_rat import poch,R as Rat
from v20kq import expgen
from math import prod
import sympy as sp

@cache
def split0(X,Y,R,U,A,C,tag):
    def rec(*args):
        D=Counter()
        for q,Z in args:
            for a,h in Z.items():D[a]+=q*h
        return {k:v for k,v in D.items()if v}
    def f(x=X,y=Y,r=R,p=U,a=A,c=C,t=tag):
        return split0(x,y,r,p,a,c,t)
    if A>0:return rec((1,f(y=Y+1,a=A-1)),(1,f(x=X+1,r=R+1,a=A-1)))
    if C>0:return rec((1,f(a=A+1,p=U+1,c=C-1)),(-1,f(r=R+1,c=C-1)))
    if A<0 and C<0:
        return rec((1,f(r=R-1,p=U+1,a=A+1)),(-1,f(r=R-1,c=C+1)))
    if A==C==0:
        if max(X,Y)>=0 and not(tag=='X'and X>=0 and Y<0 or tag=='Y'and Y>=0 and X<0):return {}
        return {('XY',X,Y,R,U,tag):1}
    if max(X,Y)<0:
        # A/A=1; or 1=((1+r)(Y+rX)-C)/r.
        if A<0:return rec((1,f(x=X+1,r=R+1,a=A-1)),(1,f(y=Y+1,a=A-1)))
        return rec((1,f(x=X+1,p=U+1)),(1,f(y=Y+1,r=R-1,p=U+1)),(-1,f(r=R-1,c=C+1)))
    if (X>=0 and Y<0)or(min(X,Y)>=0 and tag=='Y'):
        s='X'if tag=='Y'else'Y'if tag=='X'else tag
        return rec((-1 if tag=='r'else 1,f(x=Y,y=X,r=-R-U-A-2*C,t=s)))
    if Y>0:
        if A<0:return rec((1,f(y=Y-1,a=A+1)),(-1,f(x=X+1,y=Y-1,r=R+1)))
        return rec((1,f(y=Y-1,p=U-1,c=C+1)),(1,f(y=Y-1,r=R+1,p=U-1)),(-1,f(x=X+1,y=Y-1,r=R+1)))
    assert Y==0
    if C<0 and X>=0 and tag!='X':return {}
    return {('A'if A<0 else'C',X,A+C,R,U,tag):1}

# Arithmetic of short symbolic b-series. A list starts at the specified valuation.
KMAX=6
def add0(T,U,h=1):
    D=dict(T)
    for k,v in U.items():D[k]=D.get(k,0)+v*h
    return {k:v for k,v in D.items()if v}
def mul0(T,U):
    D=defaultdict(lambda:sp.S.Zero)
    for i,x in T.items():
        for j,y in U.items():
            if i+j<=KMAX:D[i+j]+=x*y
    return {k:v for k,v in D.items()if v}
def shift0(T,n,q=1):return {k+n:v*q for k,v in T.items()if v and k+n<=KMAX}
def jet0(x):return {j:sp.sympify(v)for j,v in enumerate(x)if v}
@cache
def reg0(sig):
    return jet0(expgen(lambda k:sum(p*(-u)**k for u,p in sig),KMAX))
def res0(T):
    assert all(j>=0 or sp.expand(v)==0 for j,v in T.items()),(T,)
    return {j:sp.expand(v)for j,v in T.items()if j<CAP and v}
def psi0(n,m):
    # ψ(m+1)-ψ(n-b), where m is nonnegative.
    z=defaultdict(lambda:sp.S.Zero)
    if n<=0:z[-1]=-sp.S.One
    z[0]=sp.harmonic(m)
    for j in range(1,KMAX+1):
        h=sp.harmonic(n-1 if n>0 else -n,j)
        z[j-1]-=(-1)**(j-1)*((-1)**j*(sp.zeta(j)if j>1 else 0)+((-1)**(j-1)if n>0 else 1)*h)
    return z
@cache
def ray_data(D,twist,order):
    # Twist is the b-linear coefficient of a single logarithm.
    Z=mzv(KMAX)
    linear=bool(twist)
    C=Z.base if not linear else Mat([Z.base.tolist()[0],[0]*Z.r])
    def lift(p,t):return Mat([[p]])if not linear else Mat([[p,0],[t,p]])
    U={k:lift(v,dict(twist).get(k,0))for k,v in D}
    stages=[];signed=False
    for i,j in enumerate(order):
        L=Stage(U,order[i:])
        if i==len(order)-1 and any(c!=1 for a in L.flags for _,c in a):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in U if not deg(f)[j]}
        else:U,C=L.advance(C,Z,False)
        stages.append(L)
    return C,Z,stages,signed

@lru_cache(30000)
def ray(input0,order):
    input0=tuple((polyof(f),m,a,t)for f,m,a,t in input0)
    D=Counter();T=Counter();P0=[]
    for f,m,a,l in input0:
        for k,n in facts(f):
            D[k]+=a*n
            if l:T[k]+=l*n
        if m:P0.append((f,m))
    linear=any(T.values())
    if not linear and any(l for f,m,a,l in input0):return {}
    d=tuple(sorted(D.items()));t=tuple(sorted((k,v)for k,v in T.items()if v))
    C,Z,stages,signed=ray_data(d,t,order)
    c,u=Set(D).product(P0)
    W=Mat(KMAX+1,1+int(linear));W[0,int(linear)]=c
    tab={u:W}
    for L in stages:
        tab=forward(tab,L)
        if not tab:return {}
    H=sum(tab.values(),zero(KMAX+1,L.dim if signed else C.nrows()))
    ans=finish(L,C,Z,H,show=False)if signed else coefficients(H,C,Z,KMAX)
    return shift0(jet0(ans),-len(order)-int(linear))

def integral(args,order):
    # Multivariate flint polys do not support hashing in every build.
    d=tuple((fkey(f),m,a,l)for f,m,a,l in args if m or a or l or not f.is_constant())
    return ray(d,order)

def J3(kind,X,j,R,U):
    # Extra Y line at zero index, its logarithm computed with Y^{-eta}.
    # X^X and D^j are denominators here. y,s,r are variables in that order.
    assert X<0 and j<0
    d=-X-j
    y0,s0,r0=ring().gens()[:3]
    D=1+r0
    if kind=='A':
        H=y0+s0+D;F=(r0+s0)*(1+y0)
        h=s0+D;f=r0+s0
    else:
        H=1+y0+s0
        F=D**2*s0*y0+s0+r0**2*y0
        h=1+s0;f=s0
        # C = (1+r)^2 |t-e/(1+r)|^2, and F above includes (1+r)^2.
        U+=2*(d-1+j)
    def arg(y,t):
        num=[(r0,R-1,0,0),(D,U,-2*int(kind=='C'),-2*t*int(kind=='C')),(s0,-X-1,0,0)]
        if y:num.append((y0,-1,0,0))
        num+=([(H,d-2,-2,0),(F,1-d,1,0)]if y else[(h,d-2,-2,-t),(f,1-d,1,t)])
        return integral(num,(0,1,2)if y else(1,2))
    normal=mul0(reg0(((-1,1),)),poch(d-1,-1).series(KMAX))
    normal=shift0(normal,0,sp.Rational(1,factorial(-X-1)*factorial(-j-1)))
    a=add0(arg(False,1),mul0(arg(False,0),psi0(d-1,0)))
    return shift0(mul0(normal,add0(a,arg(True,0),-1)),3)

def JA(X,j,R,U,tag):
    # A=Y+rX, s is the Schwinger parameter of X in the A=1 chart.
    s0,r0=ring().gens()[1:3]
    d=-X-j
    H=1+s0+r0;F=s0+r0
    def core(t):
        return integral([(s0,-X-1,0,-int(t=='X')),(r0,R-1,0,int(t=='r')),(1+r0,U,0,0),
                        (H,d-2,-2,-int(t=='X')),(F,1-d,1,int(t=='X'))],(1,2))
    norm0=mul0(reg0(((-1,1),)),poch(d-1,-1).series(KMAX))
    norm0=shift0(norm0,0,sp.Rational(1,factorial(-j-1)))
    if X<0:
        normal=shift0(norm0,0,sp.Rational(1,factorial(-X-1)))
        u=core(tag)
        if tag=='X':u=add0(u,mul0(core('one'),psi0(d-1,-X-1)))
    else:
        normal=shift0(norm0,0,(-1)**X*factorial(X))
        def boundary(t):
            tab={}
            # lambda shifts the power of X and gives (F/H)^lambda.
            for l in range(X+1):
                a,b0=d-2,1-d
                f=Rat(1);g=Rat()
                from v20rvjet_rat import b as bb
                for p,k,s in ((a,l,-1),(b0,X-l,1)):
                    for i in range(k):
                        y=p-i+(2 if s<0 else 1)*bb*s
                        f,g=f*y/(i+1),(g*y+f*s)/(i+1)
                def part(ell):
                    return integral([(r0,R-1+b0-X+l,1,int(ell=='r')+int(ell=='X')),
                           (1+r0,U+a-l,-2,-int(ell=='X'))],(2,))
                tab=add0(tab,mul0(f.series(KMAX),part(t)))
                if t=='X':tab=add0(tab,mul0(g.series(KMAX),part('one')))
            return tab
        u=boundary(tag)
        if tag=='X':
            u=add0(add0(u,mul0(psi0(d-1,X),boundary('one'))),core('one'),-1)
    return shift0(mul0(normal,u),2+int(tag in ('X','r')))

@cache
def bubbleG(X,Y,tag):
    # b * G, b^2 * derivative. Reconstruct the Euler-stripped series.
    a=[]
    for p in POINTS:
        setz(*p)
        a.append(transverse(X,Y,int(tag=='X'),int(tag=='Y')))
    return tuple({i:q for i in range(CAP)if (q:=restore([v[j][i]for v in a]))}for j in range(2))

@cache
def angular0(kind,X,Y,R,U,tag):
    if kind=='A':
        if tag=='Y':return J3(kind,X,Y,R,U)
        return JA(X,Y,R,U,tag)
    if kind=='C':
        if tag=='Y':return J3(kind,X,Y,R,U)
        U-=2*(1+X)
    r0=ring().gens()[2]
    def beta0(t):
        return integral([(r0,R-1,0,int(t=='r')),(1+r0,U,-2*int(kind=='C'),-2*int(t=='X'and kind=='C'))],(2,))
    G,F=bubbleG(X,Y,tag)
    if tag in('one','base'):
        return shift0(mul0(G,beta0('one')),1)
    if tag=='r':
        return shift0(mul0(G,beta0('r')),2)
    ans=shift0(mul0(F,beta0('one')),1)
    if kind=='C' and tag=='X':ans=add0(ans,shift0(mul0(G,beta0('X')),2))
    return ans

def load_center():
    from v20input import results
    f=results/'v20backr2_center.jsonl.gz'
    W=defaultdict(dict)
    with gzip.open(f,'rt',encoding='utf8')as stream:
        for line in stream:
            (c,k,X,Y,R,U,A,C,t),q=json.loads(line)
            j=int(t=='base')
            s=jet0(q)
            for key,n in split0(X,Y,R,U,A,C,t).items():
                W[key][c,k,j]=add0(W[key].get((c,k,j),{}),s,n)
    for k,z in list(W.items()):
        w={c:v for c,u in z.items()if (v:=res0(u))}
        if w:W[k]=w
        else:del W[k]
    return W

def center():
    W=load_center();t=time.monotonic();T=defaultdict(dict)
    print('cases',len(W),Counter((k[0],k[-1])for k in W),flush=True)
    for i,(key,U)in enumerate(sorted(W.items())):
        try:z=res0(angular0(*key))
        except Exception:print('failed',key,flush=True);raise
        for col,w in U.items():
            T[col]=add0(T[col],mul0(w,z))
        if i%100==0:print(i,key,round(time.monotonic()-t,1),flush=True)
    ans=[[colors[c],1-k,j,n-5,str(v)]for(c,k,j),terms in sorted(T.items())for n,v in sorted(res0(terms).items())if v]
    (results/'v20backr2_central.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print('done',len(ans),round(time.monotonic()-t,1))
    return ans

if __name__=='__main__':center()

