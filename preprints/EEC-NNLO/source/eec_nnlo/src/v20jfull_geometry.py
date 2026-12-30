"""Independent determinant, Jacobian and energy-integration checks."""
from v20jfull_audit import *
def geom():
    x,r,s,t,a,d=coords=sy.symbols('x r s t a d',positive=True)
    X=1+x;T=1+t;A=1+a;B=1+d;V=1+r
    p=x/X;q=1/X
    x0=p*t/T;y0=q*d/B
    L=a+A*r
    C0=p*(1+a*V)/(A*V*T);C1=q/(A*V*B)
    B0=p*r/T;B1=q*L/B
    r0=C0+C1+s/V
    z0=B0+B1+A*r*s;s0=z0/(A*V)
    la=r0*p*V/(T*s);lb=z0*q/(B*A*r*s);lc=r0*z0/(s*a*A*V)
    phys=sy.Matrix([x0,y0,r0,s0,la,lb,lc])
    jac=phys.row_join(phys.jacobian(coords))
    D=sy.Matrix([[r0+la+lc,-lc],[-lc,s0+lb+lc]])
    Sigma=sy.diag(r0,z0)
    Q=sy.diag(la,lb)
    jac0=x/(X**4*A*T**2*B**2*r*s**2*a)
    V0=sy.Matrix([[s*(A+a*r)/(A*V**2),r*s/V],[r*s/V,L*A*r*s]])
    P=sy.Matrix([[C0,C1],[B0,B1]])
    eta=x*(1+s*A*B*T)/(X**2*A*B*T*s)
    trials=[]
    for z in [(2,3,5,7,11,13),(7,3,2,5,11,19),(2,8,1,6,5,7),(9,6,5,3,2,8)]:
        h={j:sy.Rational(u,1+(i+2)%5)for i,(j,u)in enumerate(zip(coords,z))}
        def val(g):return g.xreplace(h)
        H=val(D)
        assert val(x0+y0+r0+s0)==1+val(s)
        assert val(Sigma)*H.inv()*val(Q)==val(P)
        assert val(Sigma)*H.inv()*val(Sigma)==val(V0)
        G=val(sy.diag(x0,y0)+Q)-val(Q)*H.inv()*val(Q)
        assert G*sy.ones(2,1)==val(sy.Matrix([p,q]))
        assert G.det()==val(eta)
        assert H.det()==val(r0**2*s0**2*A*V**2/(s**2*a*r))
        assert abs(val(jac).det())==val(jac0*r0*s0)*H.det()
        assert val(y0*lc/(la*lb))==val(s*d*X*T*r/(x*a*V**2))
        trials.append(dict(point=list(map(str,h.values())),det=str(G.det()),jacobian=str(abs(val(jac).det()))))
    return trials
def energy():
    ctx.cap=15
    k=((15,),(0,3),(5,))
    X=(0,0,-1,-1);d=(-1,0,0,-1,0)
    z=3+X[0]+X[2]
    def one(key,v,w):
        B=[(0,v,w,Q(1),0)]
        H,F=angular(*key,B)
        V=poss(H,key[1])
        if not V:
            return evaltree(key,0,False,B,kind=Star)['b']
        return checked(H,F,V[0][-2])
    lhs=one(k,X,d)
    no=one(((15,),(0,3),(15,)),X,d)
    small=[]
    for i in (0,3):
        m=list(X);p=list(d)
        for h in ang[i]:m[h]+=1
        p[i]+=1
        small.append(one(((15,15),(3-i,),(5,)),tuple(m),tuple(p)))
    def mult(d,a,b):
        C=defaultdict(int)
        for h,u in d.items():
            C[h]+=a*sy.sympify(u)
            if int(h)<1:C[str(int(h)+1)]+=b*sy.sympify(u)
        return {h:str(t)for h,t in C.items()}
    rhs=total((mult(no,5,8),small[0],mult(small[1],-1,0)))
    checkeq({'b':mult(lhs,z,4)},{'b':rhs})
    return dict(direct=lhs,without_J=no,collapsed=small,cleared_rhs=rhs,exact=True)
if __name__=='__main__':
    V=geom()
    print('Jacobian and Schur complement OK',len(V),flush=True)
    t=energy()
    print('energy IBP OK',flush=True)
    (results/'v20jfull_geometry.json').write_text(json.dumps(dict(points=V,energy=t),indent=1)+'\n',encoding='utf8')
