"""Continue known power-log germs without evaluating any new integral.
Input coeffs[h][n] multiplies u^((n+n0)/L) * log(u)^h, u=r or z.
All finite arithmetic uses arb. The two analytic tail bounds are supplied separately.
"""
from flint import arb,arb_poly,arb_series as S,ctx,fmpq as Q
from math import comb

def chart(r,r0):
    """Convert a positive r=x or r=z/(1-z) to one disk coordinate."""
    a=(arb(r)/arb(r0)).sqrt()
    return (a-1)/(a+1)

def geometric(y,N):
    """1+y+...+y^N, including y near 1."""
    t=arb(y)
    if t>1 or t<1:return (1-t**(N+1))/(1-t)
    return sum(t**i for i in range(N+1))

def tail(C,H,w,N):
    """Outer coefficient bound C*binom(n+H-1,n), including all sectors in C."""
    n=N+1
    q=abs(arb(w))
    ratio=q*(n+H)/(n+1)
    return arb(C)*q**n*comb(n+H-1,n)/(1-ratio) if ratio<1 else arb('+inf')

def reexpand(coeffs,n0,L,r0,N,variable='r'):
    """The first N+1 Taylor coefficients of the truncated germ in w.

    The input basis exponent is (n0+n)/L. Use L=1 for integer powers.
    A Taylor shift by a real center is followed by composition with a series
    having exactly zero constant coefficient, so no truncated term can leak.
    """
    if N<0 or L<1 or not arb(r0)>0:raise ValueError((N,L,r0))
    save=ctx.cap;ctx.cap=N+1
    try:
        T=S([0,1]);log1=(1+T).log()
        c=arb(r0)
        if variable=='r':
            D=2*(log1-(1-T).log())
        elif variable=='z':
            c=c/(1+c)
            D=2*log1-(1-2*(1-2*c)*T+T*T).log()
        else:raise ValueError(variable)
        # Expanding about w=0 makes D(0)=0 an exact identity.
        H=(D/L).exp()-1
        assert H[0].is_zero()
        y=c**arb(Q(1,L))
        p=arb_poly([y,y])
        t=S([0])
        for level in reversed(coeffs):
            S0=arb_poly([arb(v)for v in level])(p).truncate(N+1)
            t=t*(c.log()+D)+(S(S0.coeffs())(H) if N else S([S0[0]]))
        U=t*(((c.log()+D)*arb(Q(n0,L))).exp())
        assert U.prec>N
        return [U[j]for j in range(N+1)]
    finally:ctx.cap=save

def propagate(V,w,d,local,outside):
    """V computed from a finite germ. local bounds omitted terms on |w|=d.
    outside bounds omitted terms of the exact outer series at this w.
    """
    if not(0<arb(d)<1 and abs(arb(w))<1):raise ValueError((w,d))
    N=len(V)-1
    value=arb(0)
    for v in reversed(V):value=value*w+v
    inside=arb(local)*geometric(abs(arb(w))/arb(d),N)
    return value+arb(0,inside+arb(outside)),inside

def radius(r0,d,variable='r'):
    """Enclose |u| as a pair (lower,upper) when |w|=d. Uses R<1 for z."""
    c,t=arb(r0),arb(d)
    if not (c>0 and 0<t<1):raise ValueError((r0,d))
    f=((1+t)/(1-t))**2
    lo,hi=c/f,c*f
    if variable=='r':return lo,hi
    if variable!='z' or not hi<1:raise ValueError((r0,d,variable))
    return lo/(1+hi),hi/(1-hi)

def power_tail(C,H,rho,n0,L,M,r0,d,variable='r'):
    """Assume |c[h][n]| <= C[h]*binom(n+H-1,n)*rho^(-n/L).
    Returns the supremum bound for n>M on |w|=d, with the principal log.
    """
    lo,hi=radius(r0,d,variable)
    if not hi<arb(rho):raise ValueError((hi,rho))
    X=(hi/arb(rho))**arb(Q(1,L))
    A=arb.pi()+abs(lo.log()).max(abs(hi.log()))
    p=arb(Q(n0,L))
    return tail(sum(arb(c)*A**h for h,c in enumerate(C)),H,X,M)*(hi if n0>=0 else lo)**p

