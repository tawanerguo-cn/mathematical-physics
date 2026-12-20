"""Independent angular coefficient calculation. No input from a point fit."""
from v20angle_example import *
from v20rfseven_guard import install
from v20fast import values
from flint import fmpq_poly as Poly
from copy import copy
def generic_sources():
    checks=[]
    for cut,idx,row,nmax in [('UV',14,22,5),('RR',583,0,2),('RV',14,0,3),('UV',3,1,5)]:
        A=term(cut,idx,0,row)
        B=A.B
        j=int(cut=='UV')
        Y=list(A.numerators(nmax))
        for h,b in enumerate((Q(1,2),Q(1),Q(2))):
            point=tuple(Q(i+1+h,i+4+2*h)for i in range(B.dim))+(b,)
            P=A.P(*point);D=A.D(*point)
            lam=int(A.lam(*point))
            lhs=Poly([q(*point)/P**n for n,q in enumerate(Y)])
            line=Poly([1,2*D/P,1])
            rhs=Poly([x(*point)for x in A.numerator])
            assert lhs.mul_low(line**lam,nmax+1)==rhs.truncate(nmax+1)
        if B.dim<=5:
            z=next(A.coefficients(0,1,j,False,False))
            assert values(B,1,j,False)[j].overlaps(z)
        checks.append(dict(cut=cut,idx=idx,cone=0,row=row,N=nmax,terms=list(map(len,Y))))
    return checks
def rows(N):
    """Take the b pole and run the angular recurrence in its quotient ring."""
    A=copy(load());ctx.cap=N+9
    T=Ctx.get(('x','t','s'));x,t,s=T.gens()
    def shrink(p):
        return T.from_dict({tuple(map(int,m[:3])):v for m,v in p.terms()if not any(m[3:])})
    A.ring=T;A.lam=T.constant(6);A.P=shrink(A.P);A.D=shrink(A.D)
    A.numerator=[shrink(v)for v in A.numerator]
    ref=angular(N)
    X=Poly([0,1]);p=1+X;q=1+2*X
    def finish(T,m,n):
        # Integrate T(X)/[(1+X)^m (1+2X)^n] on 0<X<1 by two
        # truncated Laurent expansions. The two log coefficients are opposite.
        A,B=divmod(T,p**m*q**n)
        r=sum(c/(j+1)for j,c in enumerate(A.coeffs()))
        logs=[]
        for y,j,U in [(1,m,(-1+2*X)**n),(2,n,(p*Q(1,2))**m)]:
            top=Ser(B((X-1)*Q(1,y)).coeffs(),prec=j)
            row=top/Ser(U.coeffs(),prec=j)
            logs.append(row[j-1]/y)
            for k in range(2,j+1):
                r+=row[j-k]*(1-Q(1+y)**(1-k))/(y*(k-1))
        assert sum(logs)==0,(m,n,logs)
        return r,logs[0]
    for n,Y in enumerate(A.numerators(N)):
        c,r=divmod(s*Y,(1+t)**(n+1));assert not r
        U=c.compose(x,t,s-2*x-1)
        d=5+n
        g=Poly([])
        for (a,b,k),v in U.terms():
            assert not b and k<d
            k=int(k)
            g+=X**int(a)*(p**k*q**d*Q(2)**(k-d)-q**k*p**d)*(v/(k-d))
        h=g*X**2*2**(6+n)*Q(165,16)
        q0=finish(h,d+3,d)
        assert q0==ref[n],(n,q0,ref[n])
        yield list(map(str,q0))
if __name__=='__main__':
    install(850)
    ctx.dps=57
    samples=generic_sources()
    print('real kernels',samples,flush=True)
    boundary=list(rows(12))
    print('exact angle coefficients',len(boundary))
    (res/'v20angle_check.json').write_text(json.dumps(dict(samples=samples,boundary=boundary),indent=1)+'\n',encoding='utf8')
