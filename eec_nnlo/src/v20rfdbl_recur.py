"""All-N parallel moments with every pinch carried along.

The Pythonesque symbols S, V, R, X, Y, Z correspond to S0, the rotation
remainder, the Gram remainder, (2x+Dx)R, (2y+Dy)R and Dxy R.
Integer energy powers always mean simplex coordinates (T=1).
"""
from functools import lru_cache
from math import comb
from collections import defaultdict
from flint import fmpq_series as Rat,ctx,fmpq as Q
from v20rfdbl import save
ctx.cap=max(10,ctx.cap)
prec=8
b=Rat([0,1],prec=prec)
one=Rat([1],prec=prec)
def zero():return Rat([],prec=prec)

def basis(tag,i,j):return {(tag,i,j):one}
def combine(*args):
    D=defaultdict(zero)
    for c,Y in args:
        for k,v in Y.items():D[k]+=v*c
    assert all(v.prec>=prec for v in D.values())
    return {k:v for k,v in D.items()if v.coeffs()}

@lru_cache(None)
def moment(i,j):
    if min(i,j)<0:raise ValueError((i,j))
    if i+j<=1:return basis('S',i,j)
    if i>=2:return triple(i-2,j)[0]
    return triple(0,i+j-2)[2-i]

@lru_cache(None)
def triple(i,j):
    a=2+i+3*b;d=2+j+3*b;c=2+j+4*b;l=5+i+j+8*b
    def rem(m,n):
        return combine((2*(5+m+n+8*b),basis('R',m,n)),(-2,basis('V',m,n)))
    f=moment(i,j);x=moment(i+1,j);y=moment(i,j+1)
    g=combine((c/(2*l),f),(-c/(2*l),x),((2*l-c-2)/(2*l),y),(one/(2*l),rem(i,j)))
    tx=basis('X',i,j);ty=basis('Y',i,j);xy=basis('Z',i,j)
    h0=combine((c,x),(-2*a,g),(1,rem(i+1,j)),(-2*b,tx))
    h1=combine((2*d,g),(-c-1+2*b,y),(-1,rem(i,j+1)),(2*b,ty))
    h2=combine((-a,y),(-a,ty),(d,tx),(-l-1,xy))
    e=2*l-c-1-2*b
    det=(d+l+1)*e-(c+1)*a
    fxy=combine((a/det,h1),(-e/det,h2))
    fyy=combine(((d+l+1)/det,h1),(-(c+1)/det,h2))
    fxx=combine((one/c,h0),((2*l-c-2*b)/c,fxy))
    return fxx,fxy,fyy

def angular(N):
    """[z^N] (1+z x)^(1+3b+N)(1-z y)^(1+3b+N), before the colour multiplier."""
    assert N>=1
    u=[one]
    for j in range(1,N+1):u.append(u[-1]*(N+2-j+3*b)/j)
    return combine(*[((-1)**(N-i)*u[i]*u[N-i],moment(i,N-i))for i in range(N+1)])

@lru_cache(None)
def polynomials():
    """Dictionary of correction terms. Exponents ordered x,y,r,s,A,B,H,E,F."""
    import sympy as sy
    x,y,r,s,A,B,H,E,F=sy.symbols('x y r s A B H E F')
    U=(A-x*y-y*r*E)/(x*r);W=(B-x*y-y*s*F)/(x*s);Z=(H-A-B+x*y)/(r*s)
    gram=sy.Matrix([[2,1+U-E,1+W-F],[1+U-E,2*U,U+W-Z],[1+W-F,U+W-Z,2*W]])
    R=sy.expand(-r**2*s**2*gram.det()/(2*x*y)-y*(x+y+r+s)-r*s)
    V=y*r*(x+y+r)*E/A+r*y*s*F/B-r*A/H+y*r*(x+y+r+s)*E/H
    def terms(p,m):
        t=sy.Poly(sy.expand(p*m),x,y,r,s,A,B,H,E,F)
        h=sy.Poly(m,x,y,r,s,A,B,H,E,F).monoms()[0]
        return {tuple(u-v for u,v in zip(e,h)):int(a)for e,a in t.terms()}
    D={'R':terms(R,x**3*y),'V':terms(V,A*B*H)}
    assert len(D['R'])==120
    for name in ('X','Y','Z'):D[name]=defaultdict(int)
    for ((i,j,r,s,*m),a)in D['R'].items():
        assert min(r,s,*m)>=0 and max(m)>0
        k=2-i-j-r-s
        D['X'][i,j,r,s,*m]+=i*a
        D['X'][i+1,j,r,s,*m]+=k*a
        D['Y'][i,j,r,s,*m]+=j*a
        D['Y'][i,j+1,r,s,*m]+=k*a
        D['Z'][i,j+1,r,s,*m]+=i*a
        D['Z'][i+1,j,r,s,*m]-=j*a
    for name in D:
        D[name]={k:v for k,v in D[name].items()if v}
    return D

def lower(Y):
    """Expand all corrections in the five invariants before pinching."""
    O=defaultdict(zero)
    for (kind,i,j),coeff in Y.items():
        if kind=='S':continue
        for (x,y,r,s,*p),a in polynomials()[kind].items():
            O[x+i+2,y+j,r-1,s-1,*(m-1 for m in p)]+=a*coeff
    return {k:v for k,v in O.items()if v.coeffs()}

@lru_cache(None)
def expand(m):
    """Retain two masses if possible. Positive invariant powers become polynomials."""
    from v20rfour import mass,one4,edge
    a,d,h,e,f=m
    assert max(m)>=0
    # Never cancel a second denominator. Expand every remaining numerator.
    if e>=0 or f>=0:
        label='dbl'
        den=(min(-1,a),min(-1,d),min(-1,h),min(0,e),min(0,f))
    elif h>=0:
        label='ind'
        den=(-1,-1,0,-1,-1)
    else:
        label='one'
        den=(0,-1,h,-1,-1)if a>=0 else(-1,0,h,-1,-1)
    assert all(w>=z for w,z in zip(m,den)),(m,den)
    T=one4
    for u,i,j in zip((mass(7),mass(11),mass(15),edge(1,2),edge(1,3)),m,den):
        T*=u**(i-j)
    I=(7,)*(-den[0])+(11,)*(-den[1])+(15,)*(-den[2])
    val=[]
    for k,z in T.terms():
        x,y,r,s,u,v,p,q,t,b0,reg=map(int,k)
        assert not b0 and not reg

        P,Q0=p+den[3],q+den[4]
        if label=='one'and max(P,Q0)>=0:
            # A positive angular power from an expanded numerator has now
            # removed a massless pole. Restore the missing triple as M/M.
            mask=7 if 7 not in I else 11
            for l,c in mass(mask).terms():
                X=tuple(i+int(j)for i,j in zip((x,y,r,s),l[:4]))
                D=tuple(i+int(j)for i,j in zip((u,v,P,Q0,t),l[4:9]))
                val.append(('dbl',tuple(sorted(I+(mask,))),X,D,Q(z*c)))
        else:
            val.append((label,I,(x,y,r,s),(u,v,P,Q0,t),Q(z)))
    return val

def pinches(Y):
    """Reduced rows (branch,I,X,D) -> regular rational Taylor coefficients through b^7."""
    O=defaultdict(zero)
    for (x,y,r,s,*z),a in lower(Y).items():
        for label,I,(u,v,p,q),d,k in expand(tuple(z)):
            e=(x+u,y+v,r+p,s+q)
            if label=='one':
                assert min(e[2]+1-d[0]-d[4],e[3]+1-d[1]-d[4])>=0
                assert d[2:4]==(-1,-1)
            elif label=='ind':assert I==(7,11)
            else:
                assert sum(t<0 for t in d)<=1
                if I.count(7)==2:assert d[2]>=0
                if I.count(11)==2:assert d[3]>=0
            O[label,I,e,d]+=a*k
    return {k:v for k,v in O.items()if v.coeffs()}

def test(N):
    from collections import Counter
    data=[]
    for n in range(1,N+1):
        z=angular(n)
        head=[(k,list(map(str,v.coeffs())))for k,v in z.items()if k[0]=='S']
        reduced=pinches(z)
        counts=Counter(k[0]for k in reduced)
        data.append(dict(N=n,masters=head,counts=counts))
        print(n,dict(counts),flush=True)
    return data
if __name__=='__main__':
    import sys
    save(1,'allN_recur',test(int(sys.argv[1])if len(sys.argv)>1 else 4))



