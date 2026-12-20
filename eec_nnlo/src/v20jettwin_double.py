"""Angular connection for two external poles in the detector fractions.
A=1/X, B=1/Y, q=(1+n0.n1)/2. Basis V,H_A,H_B,sqrt(-D) b I_AB.
"""
import sympy as s
from functools import lru_cache
A,B,q,b=s.symbols('A B q b')
L=1-q;c=2*q-1
D=s.expand(4*q*L*A*(1-A)-(B-L-c*A)**2)
H,K,F,G,U,V=s.symbols('H K F G U V')
# H,K common spherical moments; F,G for pole A and U,V for B.
def da(X,F,G):
    return b*((4*F+G-H)/X+(4*F-G+H)/(X-1)) # no row from M1
def dg(X,F,G):
    return b*((3*G-K)/X+(12*F-3*G+3*H)/(X-1)+(-12*F+8*G-3*H+K)/(X-L))
def M(X,F,G):
    return (((1+5*b)*(L+c*X)+6*b*q*X)*F+2*b*(L-X)*G+b*((1+5*b)*c*H-2*b*L*K)/(1+8*b))/(1+5*b)
def lower(A,B,F,G,U,V):
    dA=D.diff(A);dB=D.diff(B)
    dM=M(A,F,G).diff(A)+M(A,F,G).diff(F)*da(A,F,G)+M(A,F,G).diff(G)*dg(A,F,G)
    T=-((dB+B)*da(A,F,G)-dM)
    T+=3*b/A*((dB+B)*F-M(A,F,G))+2*c*(b-s.Rational(1,2))*F
    T+=((s.Rational(1,2)+4*b)*dA/A-2*b)*U
    T-=(1+5*b)/A*(M(B,U,V)-A*U)
    T+=b*c/A*H
    return T
@lru_cache(None)
def equations():
    a=lower(A,B,F,G,U,V)
    d=lower(B,A,U,V,F,G)
    j0=H/4-K/12
    j=(F-2*G/3+j0)/(L-A)
    f=3*b*(-(A-L)*j+U-j0)/B-da(B,U,V)
    g=-(A-L-c*B)*d+D*f
    return tuple([s.factor(e.diff(w)/b/t) for w in (H,K,F,G,U,V)]for e,t in [(a,1),(d,1),(g,2*q*L)])

if __name__=='__main__':
    print('D=',D)
    for u in equations():print(*u,sep='\n')
