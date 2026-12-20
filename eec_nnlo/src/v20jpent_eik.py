"""Pinch 3: massless triangle with E=alpha0+(1-x)alpha1+r alpha2."""
from v20jpent_kummer import *
def eikmat():
    z=s.zeros(3)
    out=[s.zeros(3)for j in range(6)]
    out[0][1,:]=s.Matrix([[1,1,0]])
    out[3][1,1]=-2
    for j,x in [(2,[0,0,-1]),(3,[0,-1,0]),(5,[1,-1,2]),(1,[0,1,-1])]:
        out[j][2,:]=s.Matrix([x])
    return out
@lru_cache(None)
def lambdas():
    # monomials (r,y,x,1-r,1-y,1-x)
    t=ej(3);x=ej(2);r=ej(0);y=ej(1);v=ej(5)
    neg=lambda y:tuple(-z for z in y)
    A={(X0,0):1/(2*b),(X0,1):-1/(2*b)}
    B={(neg(t),1):-1/b}
    C={(neg(x),2):-1/b}
    AB=shiftx(sumx(A,shiftx(B,t,-1)),neg(r))
    AC=shiftx(sumx(A,shiftx(C,x,-1)),neg(v))
    BC=shiftx(sumx(shiftx(B,t),shiftx(C,x,-1)),neg(y))
    D={(X0,0):R(-1)}
    AA=shiftx(sumx(D,shiftx(AB,t,-b)),k=1/(1-2*b))
    CC=shiftx(sumx(D,shiftx(AC,k=2*b),shiftx(BC,t,-b)),neg(x))
    AAC=shiftx(sumx(AA,shiftx(AC,x,-1)),neg(v))
    return {(-1,1,0,1):AC,(0,2,0,1):CC,(0,1,1,1):BC,
          (0,1,1,2):shiftx(sumx(B,shiftx(C,k=-1)),neg(y)),
          (-2,1,0,1):AAC,(-2,1,-1,1):sumx(shiftx(AAC,r),shiftx(AC,t))}
def loop3(nu,eta,g):
    A=1-eta+g
    L=1+nu[0]-A;m=1+nu[1];n=1+nu[2]-A
    k=1+eta;D=L+m+n-k
    v,G=gamma(((A,-1),(L,1),(m,0),(n,1)),((k,0),(D,2)))
    return v,G,lambdas()[D-1,m,n,k]
def mapx(x):
    r,y,X,t,Y,v=x
    return 1+y+X+t,r,y,X,Y,v
def term3(E,det):
    dest={};k,H=norm()
    for pw,nu,eta,v in terms(E,3,det):
        p,q,f,x,y,r,V,g=pw
        ex=(r+int(det!=2),y+int(det!=1),x+int(det!=0),0,0,V)
        J,G=angular(det,g,(p-1+eta-g,q,f))
        c,Z,M=loop3(nu,eta,g)
        cc,GG=k*c*v,combine(H,G,Z)
        for (d,i),u in J.items():
            x0=add(ex,d)
            for (h,l),w in M.items():
                put(dest,(mapx(add(h,x0)),i*3+l,GG),cc*u*w)
    return {k:v for k,v in dest.items()if v}
def matrices(det):
    Q,G=connection(det)
    H=eikmat();ell=[1+3*int(det!=k)for k in (2,1,0)]
    E=[kron(g[:7,:7],s.eye(3))+kron(s.eye(7),h)for g,h in zip(G,H)]
    for k,z in enumerate(ell):E[k]+=s.eye(21)*z
    # t,1-t,u,1-u,1-tu,1-t(1-u)
    return (E[1]+E[2]+E[3],E[0],E[1],E[2],E[4],E[5])
if __name__=='__main__':
    for det in range(3):
        M=matrices(det)
        print('slopes',det,[x.eigenvals()for x in M],flush=True)
        for E in (7,14):
            a=term3(E,det)
            print(E,len(a),min((v.val()for v in a.values()),default=0),set(k[1]for k in a),flush=True)


