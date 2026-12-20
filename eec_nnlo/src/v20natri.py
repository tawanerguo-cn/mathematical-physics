"""FAf T(b) after analytic s and y integrations. b=-epsilon."""
from v20natri_r import *
from math import factorial
B=s.Symbol('b')

def poly(p):return sum(s.Rational(str(v))*B**i for i,v in enumerate(p.coeffs()))
def rat(q):
    if isinstance(q,R):return poly(q.u)/poly(q.v)
    return s.Rational(str(q))
def poch0(z,n):
    if n>=0:return prod((z+j for j in range(n)),start=s.S.One)
    return 1/prod((z-j for j in range(1,1-n)),start=s.S.One)
def beta0(j,k=0):return (poch0(B,j)*poch0(B,k))/poch0(2*B,j+k)
def reduceY():
    # Output every row after removing Gamma(1+b)Gamma(1-b)B(b,b).
    rows=defaultdict(lambda:s.S.Zero)
    for ((m,l,n,i,j),g),r in compact0(raw()).items():
        assert i==0 and (j==-1)==(g==1)
        v=rat(r)
        if g==0:
            rows[m+1,l+1,1]+=v*beta0(1+n,1)
        elif g==2:
            rows[m+1,l+1,2]+=v*B/(1+n)*(1-beta0(n+1))
        else:
            for a in range(n+1):
                k0=v*B*(-1)**a*comb(n,a)/(2*B+a)
                rows[m-n,l+1+a,2]-=k0
                for k in range(a+1):
                    rows[m-n+k,l+1,1]+=k0*comb(a,k)*(-1)**k*beta0(k)
    return {k:q for k,v in rows.items()if (q:=s.factor(v))}
def dig(z,n,degree=5):
    # psi(z+n)+gamma, with z=alpha*b.
    p=sum((-1)**(k+1)*s.zeta(k+1)*z**k for k in range(1,degree+1))
    if n>0:return p+sum(1/(z+j)for j in range(1,n))
    return p-sum(1/(z-j)for j in range(0,1-n))
def reduceS():
    poles=defaultdict(lambda:s.S.Zero);finite=[]
    for (m,n,k),v in reduceY().items():
        z=n+k*B
        if m>0:finite.append(v*factorial(m-1)/poch0(z,m))
        else:
            w=s.cancel(v*(-1)**(-m)/factorial(-m)/poch0(z,m))
            poles[k]+=w
            finite.append(w*(s.harmonic(-m)-dig(k*B,n)))
    z0=s.cancel(sum(poles.values()))
    expect=-2/B*((1+B)*beta0(1,1)-2*(1+2*B)*beta0(2,2))
    assert not s.cancel(z0-expect),(z0,expect)
    return s.factor(z0),sum(finite)
def result():
    p,v=reduceS()
    g=reg(gamma(((1,-1),(1,1),(1,1)),((1,1),(1,2)))[1])
    # k^2 G(1+b)G(1-b) B(b,b) = 2/b * g
    factor=2/B*sum(a*B**i for i,a in enumerate(g))
    w=reg(gamma(((1,1),(1,1)),((1,2),))[1])
    soft=sum(a*B**i for i,a in enumerate(w))/(B**2*(1+2*B))*(1-1/(3+2*B))
    def lseries(expr,n):
        return sum(s.series(q,B,0,n).removeO().expand()for q in s.Add.make_args(s.expand(expr)))
    raw=lseries(v,3)
    r=lseries(soft,2)
    tot=s.expand(lseries(factor*raw,2)+r)
    print('soft',r,'pole',p,flush=True)
    return {i:s.factor(tot.coeff(B,i))for i in range(-4,2)},p
def save():
    assert symcheck()
    a,residue=result()
    print(a,{i:float(x)for i,x in a.items()},flush=True)
    values=dict(scope='FAf radial coefficient Res_nu=-2b in R-S-D. Includes k^2. Multiply by the hard gluon leg L[1].',
        tau={i:str(x)for i,x in a.items()},decimal={i:str(x.evalf(42))for i,x in a.items()},
        R_regulator_residue_prefactor_removed=str(residue),angle_rows=len(compact0(raw())),
        beta_rows=[[i,j,k,str(u)]for (i,j,k),u in reduceY().items()])
    (root/'results/v20natri.json').write_text(json.dumps(values,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':save()


