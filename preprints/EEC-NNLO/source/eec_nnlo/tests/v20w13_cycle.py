"""Algebraic checks for both angular reductions, independent of the Taylor order."""
from v20rfguard import guard
if __name__=='__main__':guard(835)
from collections import Counter
import json
import sympy as s
from v20rfour import results
from v20rfcycleall import source,turn
from v20rfglobal_paths import verify
from v20cycle_probe import pols,getset
from v20rfthirteen import emit

def identities():
    X,B,Z,p,q,c,X0,B0,Z0=s.symbols('X B Z p q c X0 B0 Z0')
    b,d=s.symbols('b d')
    u=s.ones(3,1)
    M=s.Matrix([[X,p,q],[p,B,c],[q,c,Z]])
    Q=M.adjugate()*u
    F=M.det();U=sum(Q)
    diag=[X,B,Z]
    L=[(1/p+1/q-1/c)/2,(1/p+1/c-1/q)/2,(1/q+1/c-1/p)/2]
    v=[1-2*t*h for t,h in zip(diag,L)]
    def dt(g):return sum(g.diff(h) for h in [*diag,p,q,c])
    def dv(g):return sum(w*g.diff(t)for w,t in zip(v,diag))
    assert s.expand(dt(F)-U)==0 and s.expand(dt(U))==0
    assert s.cancel(dv(F)-U+2*sum(L)*F)==0
    assert s.cancel(dv(U)+2*sum(L)*U-2*sum(l*h for l,h in zip(L,Q)))==0
    A=B*Z-c*c
    D=A-p*(Z-c)-q*(B-c)
    C=B+Z-2*c
    assert s.expand(A*U-C*F-D*D)==0
    # The one dimensional shift has numerator U/F. Its leading angular
    # residue has degree two in the fixed off-diagonal entries.
    Bstar=c*c/Z
    rb=s.cancel(2*(Z-q)*D.subs(B,Bstar)/Z**2)
    assert s.cancel(s.diff(D**2,B).subs(B,Bstar)/Z**2-rb)==0
    rz=s.expand(rb).coeff(Z,-1)
    assert s.Poly(rz,p,q,c).is_homogeneous and s.Poly(rz,p,q,c).total_degree()==2
    R=[1/D,-(p*Z-q*c)/(A*D),-(q*B-p*c)/(A*D)]
    for h,r in zip(Q,R):assert s.cancel(h-D**2*r-F*h.diff(X)/A)==0
    la=Z/A
    ld=(Z-q)/D
    Y=[ld/(Z-q),(la-ld)/(Z-c),
       la*(1/Z-1/(Z-c))+ld*(1/(Z-c)-1/(Z-q))]
    assert all(s.cancel(y-r)==0 for y,r in zip(Y,R))
    extra=(la-1/C)/(Z-c)
    assert s.cancel(Q[1].diff(X)/(A*C)-extra)==0
    assert s.cancel(Q[2].diff(X)/(A*C)-la/Z+extra)==0
    F0=F.subs(X,X0)
    assert s.expand(F0.diff(B)-X0*Z+q*q)==0
    assert s.cancel(v[0]/((X-X0)*F)
                    -(1-2*L[0]*X0)*(1/(X-X0)-A/F)/F0+2*L[0]/F)==0
    z,H=s.symbols('z H')
    def sub(g):return s.expand(g.subs({Z:z+c,B:H-z+c}))
    assert sub(A)==H*z+H*c-z**2
    assert sub(D)==s.expand(H*(z+c-q)-z*(z+p-q))
    assert sub(U)==s.expand(H*(z+c+X-2*q)-(z+p-q)**2)
    # Check the two primitive formulae symbolically with arbitrary degree.
    i,m=s.symbols('i m',integer=True,positive=True)
    assert U.diff(X)==C and F.diff(X)==A
    h0,f0,C0,A0=s.symbols('h0 f0 C0 A0',positive=True)
    def der(g):return C0*g.diff(h0)+A0*g.diff(f0)
    assert s.simplify(der(-h0**(-i)/(C0*i))-h0**(-i-1))==0
    psi=h0**d*f0**(2*b-d-1)
    assert s.simplify(der(psi)/psi-d*C0/h0-(2*b-d-1)*A0/f0)==0
    # Applying the y primitive to the pole kernel in either sign of n.
    g,h,y=s.symbols('g h y')
    assert s.simplify(s.diff((h+g*y)**(1-m)/(g*(1-m)),y)
                      -(h+g*y)**(-m))==0
    return True

def gram():
    x,y,r,u,t,K,a,d,g=s.symbols('x y r s t K a d g')
    A=y*r;B=x*u
    E,U,R,F,Z=a/(x*r),t/B,(K-a-d-g-t)/A,d/(y*u),g/(r*u)
    J=1+E-R;L=1+U-F;P=E+U-Z
    G=s.cancel((x*y*r*u)**2*(4*E*U-E*L**2-U*J**2-P**2+J*L*P))
    assert s.denom(G)==1
    H=(K-t)*(A*B-A*t-B*(K-t))
    assert not s.expand(G.subs({a:0,d:0,g:0})-t*H)
    assert s.degree(H,t)==2
    for j in (0,1,2):assert 1+3-j>=2
    tables=json.loads((results/'v20rfcycleall.json').read_text(encoding='utf8'))
    W=[row for row in tables['cycles']if row['I']==[15]and row['J']in ([],[13])]
    assert len(W)==2 and all(len(row['order'])==6 for row in W)
    return dict(gramDegree=s.Poly(H,t).degree(),orders=[row['order']for row in W])

def coverage():
    summary=Counter()
    for j,I,p,J,c,l,X,D,v in source():
        if 13 not in I:continue
        assert I.count(13)==1 and I.count(15)in (1,2)
        _,K,L=turn((I,p,J),[(l,X,D,v,0)])
        _,X,D,_,_=L[0]
        assert K in ((),(5,),(10,),(13,))
        assert D[0]==D[3]==D[4]==-1 and min(D[1],D[2])>=0
        assert X[2]+2>=D[2] and X[3]+2>=D[1]
        if K in ((5,),(10,)):
            a=(0,2)if K==(5,)else(1,3)
            assert 4+sum(X[t]for t in a)-len(I)>0
        summary[I,p,J,K]+=1
    assert sum(summary.values())==1871
    return [[*k,w]for k,w in sorted(summary.items())]

def main():
    A=(2,6,4,0,7,3,8)
    paths={str(J):verify(getset(pols(J,False)),A)for J in (0,13)}
    for rows in paths.values():
        assert all(not row['negative'] and all(h==['-1']for h in row['letters'])
                   for row in rows)
    report=dict(gram=gram(),identities=identities(),source=coverage(),axes=A,paths=paths)
    emit(results/'v20w13_cycle.json',report)
    print('cycle identities, 2 paths and 1871 source rows verified')
if __name__=='__main__':main()
