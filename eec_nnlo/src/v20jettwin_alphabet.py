"""Rationalization of the angular two-pole Gram determinant. Logarithmic
letters on X, h=U+V, t=V/U. U>V are the roots fixed by the two pair masses.
"""
import sympy as s
from functools import lru_cache
from itertools import combinations
from v20jettwin_double import equations,A,B,q,D
from v20jettwin_conn import pair
from v20jetsquare_reduce import gauss_matrices

X,h,t=s.symbols('X h t')
U=h/(1+t);V=h*t/(1+t);rho=h-U*V
Y=(rho-X)/(1-X)
Q=U*V/(X*Y);W=1-h
P=(X*W+U*V)/(1-X);R=h-X
Z=(U-X)*(X-V)/(1-X)
Qp=U*V/(P*R);G=(U-V)/(X*Y)
RX=[s.S.Zero,s.S.One,rho,V,U,h,-U*V/W]
RH=[s.S.Zero,s.S.One,(1+t)**2/t,1+t,(1+t)/t,(1+t)**2/(1+t+t*t)]
RT=[t,t-1,t+1,t*t+t+1,t*t+1]
atoms=tuple([X-x for x in RX]+[h-a for a in RH]+RT)

@lru_cache(None)
def decompose(f):
    g=s.factor(f);p=[]
    for x in atoms:
        v=(X if len(p)<7 else h if len(p)<13 else t)
        frac=s.factor(x)
        # For a variable root at the current level remove its monic factor.
        n=s.fraction(frac)[0].expand()
        a=0
        if g.has(v):
            for y,j in zip(s.fraction(s.cancel(g)),[1,-1]):
                for arg,e in s.factor_list(y)[1]:
                    if arg==n or arg==-n:a+=j*e
        p.append(int(a))
        if a:g=s.factor(g/x**a)
    assert not g.free_symbols,(str(f),str(g),p)
    return int(g),tuple(p)
@lru_cache(None)
def diffs(layer):
    roots=[RX,RH][layer]
    n=(7,13)[layer]
    return {(i,j):(v,d[n:]) for i,j in combinations(range(len(roots)),2)
            for v,d in [decompose(roots[i]-roots[j])]}
def nbeam():
    M=[s.zeros(7)for _ in atoms]
    def apply(L,R,f):
        for i,j in enumerate(decompose(f)[1]):
            if j:M[i][L[0],L[1]]+=j*R
    a,b=gauss_matrices(7)
    apply((slice(2),slice(2)),a,Q)
    apply((slice(2),slice(2)),b-3*s.eye(2),1-Q)
    m=s.Matrix([[0,1],[0,-1]]);n=s.Matrix([[0,0],[-12,8]])
    R0=4*s.eye(2)+m;R1=4*s.eye(2)-m-n
    H=s.Matrix([[-1,0],[-3,0]]);K=-s.eye(2)-H
    for i,u in ((2,1/X),(4,1/Y)):
        l=slice(i,i+2)
        apply((l,l),m,Q);apply((l,l),-m-n,1-Q)
        for x,v,f in ((R0,s.eye(2),u),(R1,H,u-1),(n,K,u-1+Q)):
            apply((l,l),x,f);apply((l,slice(2)),-v,f)
    # Homogeneous maximal cut. sqrt(-D) removes the half-integer shift.
    apply((6,6),s.S.One,G**2/(Q*(1-Q)**4*(X*Y)**3))
    eq=equations()
    # Boundary-independent derivatives turned into constant residues by
    # exact rational interpolation, then checked at additional arguments.
    rows=[];vals=[]
    deriv=s.Matrix([1/X,1/Y,Q]).jacobian([X,h,t])
    for j in range(16):
        pt={X:s.Rational(5+j,23+j*4),h:s.Rational(11+j,17+j*4),t:s.Rational(7+j*j,19+j*j+j)}
        a,d,z,n=[u.subs(pt)for u in (1/X,1/Y,Q,G)]
        if not n or a==1 or d==1 or z==1:continue
        C=s.Matrix(eq).subs({A:a,B:d,q:z})
        for k,y in enumerate((X,h,t)):
            vals.append((-deriv[:,k].subs(pt).T*C/n).tolist()[0])
            rows.append([(u.diff(y)/u).subs(pt)for u in atoms])
    B0=s.Matrix(rows);V0=s.Matrix(vals)
    idx=B0.T.rref()[1];assert len(idx)==len(atoms)
    factors=B0[list(idx),:].inv()*V0[list(idx),:]
    assert B0*factors==V0
    for i,m in enumerate(M):m[6,:6]=factors[i,:]
    return M

def angular():
    m=nbeam()
    a,b=pair()
    P=[s.zeros(3)for _ in atoms]
    for R,f in ((a,Qp),(b,1-Qp),(s.eye(3),U*V*Z*W)):
        for i,k in enumerate(decompose(f)[1]):P[i]+=k*R
    return [s.kronecker_product(x,s.eye(3))+s.kronecker_product(s.eye(7),y)for x,y in zip(m,P)]

def check_flatness(M):
    x={X:s.Rational(3,7),h:s.Rational(5,8),t:s.Rational(2,5)}
    Z=[sum((v*(a.diff(g)/a).subs(x)for v,a in zip(M,atoms)),s.zeros(M[0].rows))for g in (X,h,t)]
    assert all(u*v==v*u for u,v in combinations(Z,2))

if __name__=='__main__':
    for i in range(2):print(diffs(i))
    M=angular();check_flatness(M)
    for i,(v,f) in enumerate(zip(M,atoms)):print(i,f,v.eigenvals(),v[18,:18])
