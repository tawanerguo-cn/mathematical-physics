"""Residue solution on H^3 of the double-secondary Abelian insertion.
Uses only analytic recurrences. All s-series inputs are scaled by their pole order.
See derivations/abss_series.md before use. No fits.
"""
from mpmath import mp
from functools import lru_cache

class Jet(tuple):
    # f0+f1*s+f2*s^2, independent of actual pole order
    def __new__(cls,a=0,b=0,c=0):
        if isinstance(a,Jet):return a
        return tuple.__new__(cls,(mp.mpf(a),mp.mpf(b),mp.mpf(c)))
    def __add__(self,o):
        a,b,c=self;d,e,f=Jet(o)
        return Jet(a+d,b+e,c+f)
    __radd__=__add__
    def __neg__(self):return Jet(*(-a for a in self))
    def __sub__(self,o):return self+-Jet(o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        a,b,c=self;d,e,f=Jet(o)
        return Jet(a*d,a*e+b*d,a*f+b*e+c*d)
    __rmul__=__mul__
    def __truediv__(self,o):
        a,b,c=self;d,e,f=Jet(o)
        x=a/d;y=(b-e*x)/d
        return Jet(x,y,(c-e*y-f*x)/d)
    def __rtruediv__(self,o):return Jet(o)/self
    def value(self,L):
        a,b,c=self
        return c+L*(b+L*a/2)

def Sdata(N):
    # s P moments / regularizations around each integer p=n
    s=Jet(0,1)
    F=Jet(-1,0,-mp.zeta(2))
    J0=Jet(0,0,-mp.zeta(2));J1=-J0
    K0=Jet(0,0,mp.zeta(3));K1=-K0
    H0=Jet(0,-mp.zeta(2),mp.zeta(3));H1=Jet(0,-mp.zeta(2),-mp.zeta(3))
    for n in range(2,N+1):
        p=n-1+s
        def rec(A,B,C):return ((2*p-1)*(2*C+B)-(p-1)*A)/p
        inv=1/p if n==2 else s/(p*(p-1))
        J0,J1=J1,rec(J0,J1,F)
        K0,K1=K1,rec(K0,K1,H1)
        H0,H1=H1,rec(H0,H1,inv- H1)
        F=-F
        p=n+s;l=p*(p-1)
        def V(k):
            return 1/(2*k-1+s) if n==k else s/(l-k*(k-1))
        S= -s*(2+mp.zeta(2))-K1-3*J1/2-H1-3*F/2-3*V(2)+3*V(3)/2-3*V(1)/2
        B= 2*l*S+27*V(2)-81*V(3)
        yield n,S,B

def radial(N):
    # s^2 I, s^2 P. D(2-p), D(1+p) at integers p=n with pole scaled out.
    s=Jet(0,1)
    dm=-mp.zeta(2)/2
    dp=mp.zeta(2)/2-mp.mpf(3)/4
    for n in range(2,N+1):
        p=n+s;l=p*(p-1)
        base=Jet((-1)**n,0,dm-dp)*4/(3*(2*p-1))
        I=base
        P=(base-s*s*64/27)/(8*(4*l-3))
        for k,ia,ib,pa,pb in [(2,(8,1),-8,(-1,2),(-1,8)),(3,(88,15),8,(-11,90),(-37,216))]:
            V= -1/(2*k-1+s) if n==k else s/(k*(k-1)-l)
            I+=s*V*ib/4+V*V*((2*k-1)*ia[0])/(8*ia[1])
            P+=s*V*pb[0]/(4*pb[1])+V*V*((2*k-1)*pa[0])/(8*pa[1])
        yield I,2*P
        dm=mp.one/(n-1)**2-dm
        dp=mp.one/(n+1)**2-dp

def data(N,kind='ss'):
    for (n,S,B),(I,P) in zip(Sdata(N),radial(N)):
        if kind=='ss':yield n,-I*S-P*B
        elif kind=='tree':
            s=Jet(0,1);p=n+s
            yield n,-s*(I/2+P*p*(p-1))
        elif kind=='iso':yield n,-I*S
        else:raise ValueError(kind)

def coeff(N,kind='ss'):
    """Coefficients in q=(1-sqrt(1-z))/(1+sqrt(1-z)) at physical logarithm log(4q)."""
    s=Jet(0,1)
    # 4^n B(p,p)*(2p-1) around p=n, with 4^s kept in the external logarithm
    c=Jet(4,0,-4*mp.zeta(2))
    out=[Jet()]*(N+1)
    for n,val in data(N,kind):
        p=n+s
        c=c*(2*(p-1))/(2*p-3)
        v=val*c
        out[n]+=v
        for k,j in enumerate(range(n+2,N+1,2)):
            v=v*((p+k)*(2*k+1))/((k+1)*(2*p+2*k+1))
            out[j]+=v
    return out

def evaluate(z,arr):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('open interval')
    q=z/(1+mp.sqrt(1-z))**2
    L=mp.log(4*q)
    return mp.polyval([a.value(L) for a in reversed(arr)],q)/(3*z**3)

if __name__=='__main__':
    import nlo_ss
    mp.dps=40
    for n,v in data(6):print(n,*[float(x) for x in v])
    arr=coeff(180)
    tree=coeff(180,'tree')
    for z in ('.001','.01','.25','.5','.75','.95','.99'):
        print(z,mp.nstr(evaluate(z,arr),22),mp.nstr(evaluate(z,tree),14),mp.nstr(evaluate(z,tree)-nlo_ss.components(z)[0],5))

@lru_cache(maxsize=8)
def _cached_data(N,kind,dps):
    return tuple(data(N,kind))

def miller(z,N,kind='ss',pad=None):
    """Independent O(N) resummation by ratios of Legendre Q, matched by a Wronskian.
    N counts residues in p, not powers of q. pad specifies the depth for the Miller seed.
    """
    z=mp.mpf(z)
    if not 0<z<1 or N<2:raise ValueError('need 0<z<1 and N>=2')
    x=2/z-1
    s=Jet(0,1)
    if pad is None:pad=N
    R=Jet()
    for n in range(N+pad,N-1,-1):
        p=n+s
        R=p/((2*p+1)*x-(p+1)*R)
    ans=Jet()
    for n,v in reversed(_cached_data(N,kind,mp.dps)):
        p=n+s
        R=(p-1)/((2*p-1)*x-p*R)
        ans=R*(ans+v*(2*p-1))
    # Q_s fixed by the discrete Wronskian with P_s and P_{s-1}=P_{-s}.
    j=-mp.log(z)
    P0=Jet(1,j,j*j/2+mp.polylog(2,1-z))
    W=(1+2*s)*x*P0-s*Jet(1,-j)-(1+s)*P0*R
    return (ans/W)[2]*2/(3*z**3)

def value(z,digits=24,kind='ss',extra=0):
    """Adaptive length with conservative guard, no rigorous roundoff estimate.
    For extremely close endpoints use the endpoint asymptotics or direct fold instead.
    """
    with mp.workdps(max(digits+18,mp.dps,len(str(z))+12)):
        v=mp.mpf(z)
        if not 0<v<1:raise ValueError('open interval')
        q=v/(1+mp.sqrt(1-v))**2
        N=int(mp.ceil((digits+12)/(-mp.log10(q))))+6+extra
        N=32*((N+31)//32)
        if N>100000:raise ArithmeticError('For this angle use endpoint expansion or direct integration. Adaptive sum exceeds 100000 terms.')
        return miller(v,N,kind)
