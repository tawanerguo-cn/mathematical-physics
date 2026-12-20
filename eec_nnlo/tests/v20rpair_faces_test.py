"""Independent checks of the simple-face projection, including overlap subtraction."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rvjet_rat import gamma,b,R,reg
from v20rpair import results
import sympy as s,json
def gam(num,den,bpower=0,fac=1):
    v,g=gamma(num,den);q=(v*fac*b**bpower).series(1);r=reg(g)
    return tuple(s.expand(sum(t*q.get(k-j,0) for j,t in enumerate(r)))for k in (-2,-1))
def exact(p):
    return gam([(p+1,1),(0,4),(p-2,6)],[(p+1,5),(p,6)])
def by_faces(p,u,v,w):
    assert 4%u==0 and 6%(u+v+w)==0
    a=4//u;c=6//(u+v+w)
    assert a!=c
    def H(j):return [(1,j*v),(1,j*w)]
    t1=gam(H(a)+[(p-2,6-(u+v+w)*a)],[(p,6-u*a)],-1,s.Rational(1,4))
    if p>2:return t1
    t2=gam(H(c)+[(p+1,1+u*c),(0,4-u*c)],[(p+1,5),(p,6-u*c)],-1,s.Rational((-1)**(2-p),6))
    return tuple(s.expand(x+y)for x,y in zip(t1,t2))
def moving(M):
    # The A7-infinity face of the (3,3,7,7,15,23) scalar determinant,
    # W_15=W_23=s=1/2.  Here Phi=(1+X)^2/(2+X) and e=0.
    u,x=s.symbols('u x')
    Q=(1+x)**2/(2+x)
    F=1/(1+x)**4/(2+x)
    X=1/s.sqrt(1+u)-1
    root=(F/x/(1+u*s.diff(Q,x))).subs(x,X)
    S=s.series(root,u,0,M+1).removeO().expand()
    for k in range(M+1):
        b0=s.series((-Q)**k*F,x,0,k+2).removeO().expand().coeff(x,k+1)
        assert b0==S.coeff(u,k),(k,b0,S.coeff(u,k))
    assert S.coeff(u,-1)==-1
    return [str(S.coeff(u,k))for k in range(M+1)]
def anomalous(M):
    # h -> 0 of the actual scalar (7,11) denominators at A7=W11=1.
    # Use w=h xi and absorb 2/9 in u.  Partial CT_xi is checked separately.
    u,x,w=s.symbols('u x w')
    Q=(1+w)*(1+x+w)
    F=x/((x+w)*(1+w))
    # moving root of w+u Q=0. Use an exact truncated rational jet.
    from flint import fmpq_series as Series
    def ser(v):return Series(v,prec=M+3)
    b=ser([0,1]);T=[]
    # At u^k multiplying by x^k gives a polynomial of degree <=2k.
    for i in range(1,2*M+3):
        W=ser([0])
        for _ in range(M+1):W=-b*(1+W)*(1+i+W)
        G=i/((i+W)*(1+W)*(1+b*(2+i+2*W)))
        T.append([s.Rational(str(G[k])) for k in range(M+1)])
    vals=[]
    for k in range(M+1):
        # [w^k] (-Q)^k F
        d=s.expand((-1)**k *sum(
            s.binomial(k-1,j)*s.binomial(k,r)*(1+x)**(k-r)*(-1/x)**(k-j-r)
            for j in range(k+1)for r in range(k-j+1)))
        assert all(y[k]==d.subs(x,i) for i,y in enumerate(T,1)),(k,d)
        vals.append(str(d.coeff(x,0)))
    return vals
def test():
    from v20rpair_faces import profiles
    overlap={}
    for p in range(1,10):
        v=exact(p)
        for w in [(1,1,1),(2,1,3)]:
            z=by_faces(p,*w)
            assert v==z,(p,w,v,z)
        overlap[p]=list(map(str,v))
    G=list(profiles((7,11)))
    assert any(side=='left'and q==1 for side,J,D,N,T,beta,v,q,e in G)
    H=list(profiles((7,15,23)))
    assert any(J==(7,) and e==0 and side=='inf'for side,J,D,N,T,beta,v,q,e in H)
    data=dict(overlap=overlap,regular=moving(7),exceptional=anomalous(12))
    print(data)
    (results/'v20rpair_faces_test.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':test()
