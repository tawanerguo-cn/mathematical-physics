"""Analytic same-quartet RR, masks with one detector not coupled to the two spectators."""
from collections import defaultdict
from functools import lru_cache
from math import comb,factorial
from flint import fmpq_mpoly_ctx as Ring, arb
from v20cl import C,ctx,Q,colors,getlines,mult,gauss,B,half,results
def read4():
    return {tuple(e):T for e,T in getlines('RR')if e[-2:]==[15,15] and not set(e)-{3,5,9,12,13,15}}

@lru_cache(None)
def bridge(i,r,s):
    # powers in b2,b3. Variables a,d are extra Schwinger parameters for 02 and 03.
    R=Ring.get(('b2','b3','a','d','w','W','U','Dinv','x','q'))
    y,z,a,d,w,W,U,J,x,q=R.gens()
    A=U+w*a+W*d
    B=1+w*y+W*z
    K1=(A-x)*(B-1)+x*w*W*(a-d)*(y-z)*J
    if i<2:
        extra=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1) if i==2 else(W,w,-1)
        extra=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
               (1,1,1,0,0,-u*(A-q+sgn*v*q*(a-d)*J)*(B-q+sgn*v*q*(y-z)*J))]
    out=[]
    for j,al,extra_s,inv_al,hpow,p in extra:
        for n in range(max(0,r+s-1),r+s+1):
            for m,v in (p*K1**n).terms():
                i1,i2,t,o,l,L,c,d1,g,k=map(int,m)
                if (i1,i2)!=(r,s):continue
                fac=v*(-1)**(n+r+s)*factorial(r)*factorial(s)/factorial(n)
                out.append((j+n,al,extra_s,inv_al,hpow,t,o,l,L,c,d1,g,k,fac))
    return out

def terms(e,m):
    m=tuple(map(int,m))
    g=e.count(13);f=e.count(3)-m[0];i=e.count(5)-m[1];j=e.count(9)-m[2];l=e.count(12)-m[7]
    r,s=m[4],m[5]
    assert f+i+j+l+g-r-s==1
    cross=[v for a,p in enumerate((3,6,8,9)) for v in [a]*m[p]]
    [c]=cross
    for k,al,ext,inv,hpow,t,o,w,W,u,D,x,q,fac in bridge(c,r,s):
        v=fac*mult(i,t)*mult(j,o)
        if not v:continue
        a=i+t;d=j+o
        # Keep x^R (1-x)^(-eta-K) inside the averaged kernel.
        key=(x-f,k-f,q,al,ext,inv)
        wt=(k-f-a-d,D,l,g,k-f-a-d-u+D,w-a,W-d,hpow)
        yield key,wt,v

def compile4(T):
    tab=defaultdict(lambda:defaultdict(lambda:Q(0)))
    for e,R in T.items():
        memo={}
        for ci,n,m,p,d in R:
            if m not in memo:memo[m]=list(terms(e,m))
            for key,wt,c in memo[m]:tab[key,wt][e,colors[ci],n]+=c*Q(p,d)
    return {k:{r:v for r,v in t.items() if v}for k,t in tab.items() if any(t.values())}

def grouped(h,tab):
    b=h-1
    def fac(wt):
        k,D,l,g,A,i,j,H=wt
        return (Q(1)*mult(2*h+1,k)*mult(h+D,-l)*mult(3*h+1+A-l,-g)
              *mult(h,i)*mult(h,j)/mult(2*h,i+j)*h**H)
    raw=defaultdict(lambda:defaultdict(lambda:0))
    for (key,wt),terms in tab.items():
        w=fac(wt)
        for (e,c,n),v in terms.items():raw[key][e,c]+=v*w*b**n
    return raw

def short(h,tab):
    groups=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (x,k,q,al,s,u),D in grouped(h,tab).items():
        assert x>=-2 and k>=x
        for n in range(x+3):
            for key,v in D.items():
                groups[k-n,q,al,s,u][key]+=v*comb(x+2,n)*(-1)**n
    return groups

def core(h,N):
    eta=2*h+1
    L=4*h-2
    @lru_cache(None)
    def F(k,q):
        p=5*h-3+q
        return 1/(p*(p+1)),gauss(eta+k,p,p+2)
    @lru_cache(None)
    def Y(k,q,al,s,u):
        w,T=F(k,q)
        H=h+s
        A=T.flip().wt(u,eta-L-H-2+al)
        U=A.euler(L,H,N).flip()
        Z=U.euler(L+half**(3*N//4),4*h-1,N)
        return w,Z
    return Y

def value4(b,tab,angles,N):
    h=1+b;Y=core(h,N)
    pref=((-3*arb.const_euler()*b).exp()*B(h,h)*(2*h+1).gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    out=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:C(0))))
    for M,D in short(h,tab).items():
        w,Z=Y(*M)
        if not Z.v[0,0].is_finite():raise ArithmeticError(M)
        zz=Z.values([s for s in angles if s!='C_parameter'],N)
        if 'C_parameter'in angles:
            zz['C_parameter']=6*Z.beta(3*h-2,h+1,N+30)
        for s,v in zz.items():
            if s!='C_parameter':
                z=C(s)
                v*=z**(2*h-3)*(z*(1-z))**b
            for (e,c),d in D.items():out[e][s][c]+=pref*w*d*v
    return out

