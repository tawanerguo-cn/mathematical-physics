"""Closed ring projection for SS and GS, for general rational z."""
from v20nags_proj import *
from math import comb
def ss(v,z):
    a,u,b,c,_,d,f,g=v
    Z2=E**2-4*s/z
    return (a+u*Z2+b*z0*Z2/lam2+c*(2*z0**2*Z2+(lam2-Z2)*(lam2-z0**2))/(2*lam2**2),
            d*z0+f+g*(Z2+z0**2), d+g*z0)
def gs(v,z):
    # mu_i= <r^i> ring moments with r=(E+Z)/2, G/t=2zr/k-1
    a,u,b,c,_,d,f,g=v
    K0=z*E+(1-2*z)*k
    J=4*z*(1-z)*xi
    N2=K0**2-J
    q=s/N2
    q2=q**2
    mu=[F.make(1),q*K0,q2*(K0**2+J/2),q*q2*K0*(K0**2+3*J/2),
        q2**2*(K0**4+3*J*K0**2+3*J**2/8)]
    r=k/z
    # divide the numerator poly B by 1-r'/r, using B(r)=2 T/(zk) * slope

    N=[sum(r**(n-i)*mu[i] for i in range(n+1)) for n in range(5)]
    # remove constant residue using T=(k²-zkE+zs).  1/(1-r'/r) -> k*sqrt(N2)/|T|
    # mu^2/(1-j^2) => r²/4 * [1/(1-r'/r) - 1]
    def prod(P,Q,R):
        return sum(comb(P,i)*comb(Q,j)*2**(i+j)*(-E)**(P-i)*(-1)**(Q-j)
                   *R[i+j]/r**j for i in range(P+1) for j in range(Q+1))


    A=a*mu[2]+u*prod(2,0,mu[2:])+b*prod(1,1,mu[2:])+c*prod(0,2,mu[2:])
    B=v[4]+d*prod(2,0,N)+f*prod(1,1,N)+g*prod(3,1,N)
    zp=2*r-E
    slope=d*(zp+z0)+f+g*(zp**2+zp*z0+z0**2)
    return A-r**2*B/4,r**2/(2*z)*slope
def transform(A,vals):
    assert all(v.d==C.constant(1) for v in vals)
    args=[v.n for v in vals]
    return F(A.n.compose(*args),A.d.compose(*args))
def spoly(v,z):
    a,b,c=ss(v,z)
    T,g,W,Y=map(F,C.gens())
    vals=(T*(1+g),T*W,T**2*g,Y)
    P=T*(1-g)
    p,r,s=(transform(f,vals) for f in (a,b,c))
    return p+P*r,p-P*r,p,s*P*T
def gpoly(v,z):
    a,b=gs(v,z)
    T,w,v,Y=map(F,C.gens())
    g=w*v
    W=w+z*(1-w)*(1-v)
    vals=(T*(1+g),T*W,T**2*g,Y)
    P=T*((1-z)*w+z*v)
    p,r=(transform(f,vals) for f in (a,b))
    return p+P*r,p-P*r
def path(gs,z):
    return folder/f'{"gs" if gs else "ss"}{str(z).replace("/","_")}.json.gz'
def make(gs,z):
    import psutil
    start=time.time()
    out={}
    for key,v in basis().items():
        for i,p in enumerate((gpoly if gs else spoly)(v,z)):
            out[key,i]=p
            print(key,i,len(p.n),len(p.d),p.d.factor(),round(time.time()-start,2),psutil.Process().memory_info().rss//10**6,flush=True)
    save(path(gs,z),out)
if __name__=='__main__':
    import sys
    from fractions import Fraction
    for s0 in sys.argv[1:]:
        make(s0.startswith('g'),Fraction(s0[2:] or '1/2'))

