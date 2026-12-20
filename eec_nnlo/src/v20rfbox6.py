"""All powers of the irreducible rectangle by a six-dimensional Gauss recurrence.

This route uses neither a sector decomposition nor a stored low-power coefficient.
The value returned for each angular power is in K units and uses b=-epsilon.
"""
from itertools import product
from functools import lru_cache
from pathlib import Path
from math import comb
from flint import ctx,fmpq as Q,fmpq_series as Ser
import sympy as sp
from v20mzv import MZV
from v20kq import expgen
import json

def matrices():
    I=sp.eye
    F=sp.Matrix([[-1,2,0],[0,0,1],[0,0,1]])
    E=sp.diag(0,1,2)
    K=sp.kronecker_product
    A=K(F,I(2))+K(I(3),sp.Matrix([[0,1],[0,-1]]))
    B=K(E,I(2))+K(I(3),sp.Matrix([[0,0],[9,-7]]))
    return A,B

def seed(order):
    """Regular endpoint moment of x^b (f^2,f h,h^2) tensor (g,theta g/b) at a=d=-3b."""
    Z=MZV(order)
    @lru_cache(None)
    def moment(w):
        if not w:return sp.S.One
        if w[0]:return moment(w[1:])
        return sp.expand((-1)**sum(w)*Z.G(w)-moment(w[1:]))
    A,B=matrices()
    y=sp.Matrix([1,0,1,0,1,0])
    assert A*y==y
    out=[]
    def descend(k,q,w):
        if not any(q):return
        out[k]+=q*moment(w)
        if k<order:
            descend(k+1,A*q,(0,)+w)
            descend(k+1,B*q,(1,)+w)
    out=[sp.zeros(6,1)for _ in range(order+1)]
    descend(0,y,())
    return Z,[v.applyfunc(sp.expand)for v in out]

def vec(Z,series):
    r=[ [ [Q(0) for _ in series] for col in Z.basis ]for k in range(6)]
    for j,v in enumerate(series):
        for k,t in enumerate(v):
            for u in sp.Add.make_args(t):
                if not u:continue
                a,b=u.as_coeff_Mul()
                m=Z.basis.index(b)
                assert Z.w[m]<=j
                r[k][m][j]+=Q(str(a))
    return [[Ser(c)for c in row]for row in r]
def decoded(Z,v):
    return [sp.expand(sum(sp.Rational(str(t[k]))*a for t,a in zip(v,Z.basis)))for k in range(ctx.cap)]

class Rectangle:
    def __init__(self,through=0):
        if not 0<=through<=4:raise ValueError(through)
        n=through+4
        self.through=through
        ctx.cap=n+1
        b=self.b=Ser([0,1])
        Z,raw=seed(n)
        self.Z=Z
        # Restore the physical derivative, then include the common Gamma quotient.
        G=expgen(lambda j:2*(-4)**j+2*(-2)**j-(-7)**j-(-8)**j,n)
        V=[]
        for k in range(n+1):
            U=sp.zeros(6,1)
            for j in range(k+1):
                U+=G[k-j]*raw[j]
            V.append(U.applyfunc(sp.expand))
        y=vec(Z,V)
        for k in (1,3,5):y[k]=[z*b for z in y[k]]
        self.start=self.shift(self.shift(y,0,0),0,1)
        h=8/(1+b)*(1+4*b)**2*((1+2*b)*(2+2*b))**2
        for i in range(1,4):h/=(i+7*b)*(i+8*b)
        self.pref=[h]
        self.scaling=[Ser([1])]
    def shift(self,V,r,s):
        """a=-r-3b to a-1. d=-s-3b fixed. V has three pairs of constant moments."""
        b=self.b
        a=-r-3*b;d=-s-3*b
        t=1+b-a
        inv=1/t
        den=1/(2-b-a)
        tau=(1-a)*inv
        U=[[]for _ in range(6)]
        for c in range(self.Z.r):
            u=[0]*4
            for k in (2,1,0):
                y=V[2*k][c];z=V[2*k+1][c]
                # [d,1] (I+M) V, with (2+M-N) inverse on the left.
                L=(1+(k-1)*b)*(d*y+z)+(d-b)*z
                if k<2:L+=(2-k)*b*(d*V[2*k+2][c]+V[2*k+3][c]-u[k+1])
                u[k]=den*L
                U[2*k].append(y+inv*(z-u[k]))
                U[2*k+1].append(tau*(z-u[k]))
        return U
    def factors(self,N):
        b=self.b
        for k in range(len(self.pref),N+1):
            self.pref.append(self.pref[-1]*(k+1+3*b)**2/((k+3+7*b)*(k+3+8*b)))
            self.scaling.append(self.scaling[-1]*(k+1+4*b)*(k+2+2*b)/(k*(k+1+3*b)))
    def iterate(self,N,audit=0):
        if N<0:raise ValueError(N)
        ctx.cap=self.through+5
        self.factors(N)
        prev=[]
        for n in range(N+1):
            cur=[]
            den=self.pref[n]
            Y=[Ser([])for _ in range(self.Z.r)]
            for i in range(n//2+1):
                j=n-i
                if not n:M=self.start
                elif i==j:M=self.shift(prev[i-1],i,j+1)
                else:
                    M=self.shift(prev[i],j,i+1)
                    if i and n<=audit:
                        B=self.shift(prev[i-1],i,j+1)
                        assert all(not (u-v)for X,H in zip(M,B)for u,v in zip(X,H))
                cur.append(M)
                g=self.scaling[i]*self.scaling[j]*(1 if i==j else 2)
                for k,u in enumerate(M[0]):Y[k]+=u*g
            raw=decoded(self.Z,[t*den for t in Y])
            assert raw[0]==sp.Rational(8*(n+1)*2**n,(n+2)*(n+3)),(n,raw[0])
            yield n,raw
            prev=cur
    def coeff(self,N,audit=0):
        return dict(self.iterate(N,audit))[N]
def multiply(raw,which=None,color=0):
    w=[sp.Rational(0)]*max(len(raw),5)
    if which in (None,1):w[0]-=1;w[2]+=1
    if which in (None,2):
        w[0]+=3;w[1]+=4;w[2]-=sp.Rational(1,2);w[3]-=1;w[4]+=sp.Rational(1,2)
    f=[1,sp.Rational(-3,2),sp.Rational(1,2)][color]
    return {str(i-4):str(sp.expand(f*sum(raw[j]*w[i-j]for j in range(i+1))))for i in range(len(raw))}
def extract(N=32,through=1):
    R=Rectangle(through)
    data={}
    for n,q in R.iterate(N,6):
        data[n]=dict(raw=list(map(str,q)),FFF=multiply(q))
    return dict(scope='Irreducible rectangle only. K, b=-epsilon. N gives z^(N-1+3b). Raw from b^-4, before multiplying the residue polynomial.',
                method='six ordinary moments, integer Gauss contiguous shifts',maxN=N,maxB=through,angular=data)
if __name__=='__main__':
    import sys
    out=extract(*map(int,sys.argv[1:]))
    f=Path(__file__).resolve().parents[1]/'results'/'v20rfbox6.json'
    f.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(f,out['maxN'],out['maxB'])
