"""Top two Laurent layers of the third-order RR rapidity pole."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_ib import *
from v20input import colors
def pair(x,y=0):return P([Q(x),Q(y)])
def jet(q):
    return P([q[0],q[1]])
@cache
def H(m):return sum((Q(1,j)for j in range(1,m+1)),Q(0))
def coeff(n):
    return Q(factorial(n-1)) if n>0 else Q((-1)**(-n),factorial(-n))
def gprod(r,N,D=()):
    # Leading two terms of b^r times a balanced product of shifted Gamma functions;
    # Euler's constant omitted from all Gamma factors.
    q=Q(1);s=Q(0)
    for sign,L in ((1,N),(-1,D)):
        for n,a in L:
            assert n>0 or a
            if n<=0:r-=sign
            c=coeff(n)/(a if n<=0 else 1)
            q=q*c if sign==1 else q/c
            s+=sign*a*H(n-1 if n>0 else -n)
    assert r>=0,(r,N,D)
    return jet(pair(q,q*s)*b**r)
def digamma(n,a):
    # b times psi(n+a*b)+EulerGamma
    return pair(-Q(1,a)if n<=0 else 0,H(n-1 if n>0 else -n))
def B0(i,j):
    return beta(i,0,j,0)
@cache
def beta(i,s,j,t):
    # b times the finite part in eta of B(i+s*b+eta, j+t*b-eta).
    if s+t==0 and i+j<=0:return P([])
    if t==0 and j<=0:return beta(j,t,i,s)
    if s==0 and i<=0:
        G=gprod(0,[(j,t)],[(i+j,t)])
        return jet(G*coeff(i)*(pair(0,H(-i))-digamma(j,t)))
    return gprod(1,[(i,s),(j,t)],[(i+j,s+t)])
@cache
def innerG(i,j):
    # b G(i,j).
    return gprod(1,[(1-i,1),(1-j,1),(i+j-1,-1)],[(i,0),(j,0),(2-i-j,2)])
@cache
def outer(z,m):
    # b G(-z, -h-m), b^2 d_eta G(-z+eta, -h-m).
    k=-z;t=-m-1
    N=[(1-k,1),(1-t,2),(k+t-1,-2)]
    D=[(t,-1),(2-k-t,3)]
    if k==0:return P([]),gprod(2,N,D)
    assert k==1
    g=gprod(1,N,D+[(k,0)])
    l=-digamma(1-k,1)+digamma(k+t-1,-2)-digamma(k,0)+digamma(2-k-t,3)
    return g,jet(g*l)
def rf(m,n):
    w=one
    for i in range(n):w*=m+i
    return w
def Z(k,x):
    return rf(1-x,k)/factorial(k) if k>=0 else P([])
def intB(u,v,d,e):
    # b^2 FP_eta integral_0^1 t^(u-eta-1) (1-t)^(v+eta-1) B_t(d+b,e+b) dt,
    # d,e nonpositive integers. Keep b^0,b^1 only.
    C=comb(-d-e,-d)
    # Constant interior pole, plus the two unshifted-endpoint resonances.
    res=C*B0(u,v)
    res+=b*C*(Z(-u,P([v,1]))[1]+Z(-v,P([u,-1]))[1])
    for sign,n,j,t,h in ((1,u,v,d,e),(-1,v,u,e,d)):
        for k in range(-n-t+1):
            q=Z(k,b+h)*Z(-n-t-k,P([j]))
            fac=one if t+k==0 else b*Q(1,t+k)
            res+=sign*q*fac
    return jet(res)
@cache
def inner(tag,x,y,r,p,exterior):
    # b^2 FP_radial, b*Res_radial for the additional X3 log derivative.
    if tag=='G':
        T=innerG(-x,-y)
        if not exterior:return jet(T*B0(r,-p-r)),P([])
        F=beta(r,0,-p-r,2)
        res=rf(2*b-p,-r)*Q((-1)**(-r),factorial(-r))if r<=0 else P([])
        return jet(T*F),jet(T*res)
    if tag=='C':
        return jet(innerG(-x,-y)*beta(r,0,-p-r+2+2*x,2)),P([])
    assert tag=='A';n=-y
    out=P([])
    if x>=0:
        for j in range(x+1):
            R=gprod(1,[(n-1-j,-1)],[(n,0)])
            T=beta(r+1+j-n,1,-r-p+1-j+2*x,1)
            out+=R*T*comb(x,j)*rf(1+x-j+b,j)
    else:
        m=-x
        G=gprod(0,[(m+n-1,-1)],[(n,0),(m,0)])
        for j in range(m):
            u=-r-p-j;v=r
            out+=G*comb(m-1,j)*(-1)**j*intB(u,v,1-m+j,2-m-n)
    return jet(out),P([])
def run(mirror=False):
    D={}
    for k in (3,2):
        D[k]=[P([])for _ in range(7)]
        for u in (0,3,1,2):
            T=compact(u,k,mirror);part=[P([])for _ in range(7)]
            for (col,z,m,tag,x,y,r,p),q in T.items():
                g,d=outer(z,m)
                f,a=inner(tag,x,y,r,p,u in (0,3))
                part[col]+=q*(g*f+(d*a if u==3 else 0))
            # prefactor = 1/(2h Gamma(h)); inverse Mellin sign and 1/2
            part=[jet(j*(1-b)/4)for j in part]
            print(u,k,list(map(str,part)))
            D[k]=[x+y for x,y in zip(D[k],part)]
        print('all',k,list(map(str,D[k])))
    corr=json.loads((results/'v20backrad_deriv.json').read_text())
    P0=[jet(a+(5+5*b)*t+b*Q(dc))for a,t,dc in zip(D[2],D[3],corr)]
    print('NLP',list(map(str,P0)))
    out={c:{'lp':[str(t[0]),str(t[1])],'nlp':[str(v[0]),str(v[1])]}for c,t,v in zip(colors,D[3],P0)}
    return out
if __name__=='__main__':
    out=run()
    (results/'v20backrad_two.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

