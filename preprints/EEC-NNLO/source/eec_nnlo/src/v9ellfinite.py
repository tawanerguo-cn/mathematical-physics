"""All Laurent coefficients through epsilon^0 of the selected RRg monomial.
Taylor jets only. No fit to values at finite dimension."""
from v9ellpole import np,mp,root,json,spence
from scipy.special import roots_legendre,zeta
from math import log,pi
def mul(a,b):
    return np.array([sum(a[k]*b[j-k] for k in range(j+1)) for j in range(4)])
def exp(a):
    _,x,y,z=a
    return np.array([1.,x,y+x*x/2,z+x*y+x**3/6])
def gamm(n,k):
    return np.array([0.,k*(-np.euler_gamma+(n==2)+1.5*(n==3)),
            k*k*zeta(2,n)/2,-k**3*zeta(3,n)/3])
def axis(T,D):
    # Kbar = delta K, G = C(D), evaluate the hypergeometric series derivatives
    n=int(52/-log(max(T)))+5
    k=np.arange(1,n,dtype=float)
    H=np.r_[0,np.cumsum(1/k)];J=np.r_[0,np.cumsum(k**-2)];W=np.r_[0,np.cumsum(k**-3)]
    F=np.polynomial.polynomial.polyval
    K=mul(2*np.array([1,2,0,0]),np.array([F(T,b) for b in [np.ones(n),-H,(J+H*H)/2,-(H**3+3*H*J+2*W)/6]]))
    i=np.arange(1,n+1)
    # log ratio at n=i-1 is -4/i *delta and (4 H_n^(2)-4 zeta2 +8/i^2) *delta²
    L=4*J-4*zeta(2)+8/i**2
    C=(T/D)*np.array([F(T,b/i) for b in [np.ones(n),-4/i,L+8/i**2,np.zeros(n)]])
    assert max(abs(C[0]+np.log(D)/D))<1e-9
    return K,C
def cross(T,D,n):
    p,w=roots_legendre(n)
    # Symmetric quadrature on each side of D, squared endpoint map.
    y=(1+p)/2
    r=y*y/(y*y+(1-y)**2)
    wr=w*y*(1-y)/(y*y+(1-y)**2)**2
    t=T[:,None];d=D[:,None]
    B0=-np.log(d)/d;B1=-4*spence(d)/d
    val=np.zeros((2,len(T)))
    for side in (-1,1):
        width=(d if side<0 else t)
        R=width*r
        x=d+side*R;xx=t-side*R
        A0=-np.log(x)/x-B0;A1=-4*spence(x)/x-B1
        q=(d-R)/(R*d)
        if side<0:
            m=4*np.log(r)-3*np.log(xx)
        else:m=4*np.log(R)-3*np.log(t*x)-np.log(d)
        val[0]+=2*((width*A0*q)@wr)
        val[1]+=2*((width*(A1*q+A0*((4+np.log(x*xx*d))*q+m/R)))@wr)
    return val
def angular(T,D,n):
    K,C=axis(T,D)
    db=2*gamm(1,1)-gamm(2,2)
    dt=gamm(2,2)+gamm(1,1)-gamm(3,3)
    W=mul(exp(-db),[1,0,-4*zeta(2),15*zeta(3)])
    G=mul(W,K)
    G[1]+=C[0]
    G[2]+=C[1]+C[0]*(4-K[0])
    G[3]+=C[2]+C[1]*(4-K[0])+C[0]*(4-K[1])
    G[2:]+=cross(T,D,n)
    return mul(2*exp(-dt),G)
def grid(n):
    u=np.arange(-n,n+1)*4.5/n
    a=np.exp(np.sinh(u))
    return 1/(1+a),a/(1+a),np.cosh(u)*a/(1+a)**2*4.5/n
def laurent(z,n,l):
    S,L,w=grid(n)
    H0=1-z+z*S
    T=z*S/H0;D=(1-z)/H0
    J=angular(T,D,l)
    # v and S product, stable complementary energies
    v,V,t=grid(n)
    H=H0[:,None]+z*L[:,None]*v
    x=L[:,None]*v/H;y=L[:,None]*V
    X=(S[:,None]+(1-z)*L[:,None]*V)/H;Y=S[:,None]+L[:,None]*v
    A=w[:,None]*t*z**3*(x*y)**4/(X*Y*H0[:,None])*L[:,None]/H
    B=2*np.log(x*y*S[:,None])
    E=np.array([(A*B**k).sum(axis=1)/f for k,f in enumerate([1,1,2,6])])
    ext=3*(gamm(1,1)-gamm(2,2))-2*gamm(1,1)+gamm(2,2)
    ext[1]+=log(z*(1-z))-3*np.euler_gamma
    M=mul(exp(ext),mul(J,E).sum(axis=1))
    return M*np.array([1,-1,1,-1])/4
if __name__=='__main__':
    old=json.loads((root/'results/v9ellpole.json').read_text())['FFA']
    o={'scope':'One RRg numerator term only; includes N5. eps^-3 to eps^0. FAA=-FFA/2.', 'rows':{}}
    for key,q in old.items():
        z=float(key)
        a=laurent(z,90,120);b=laurent(z,145,220)
        err=max(abs(a-b)/(1+abs(b)))
        print(z,b,err,flush=True)
        assert np.allclose(b[:2],[float(q['eps_m3']),q['eps_m2']],rtol=1e-8,atol=1e-16)
        o['rows'][key]=dict(low=a.tolist(),high=b.tolist(),scaled_difference=float(err))
    (root/'results/v9ellfinite.json').write_text(json.dumps(o,indent=1)+'\n')
