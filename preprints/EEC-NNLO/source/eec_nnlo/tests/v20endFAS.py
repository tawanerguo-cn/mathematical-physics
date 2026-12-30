"""Independent pointwise checks of the s=0 Gram remainder, before integration."""
from v20endFASred import read,output,alpha,ibp,Q
from v20endFAsplit import split60
from v20jetdbl_over import read as independent
from math import prod

def power(X,e):
    return prod((x**h for x,h in zip(X,e)),start=Q(1))
def check(c,point):
    x,y,r,s,E,U,R,F,Z,b=map(Q,point)
    A=x*r*E+x*y+y*r*R
    T=x*r*E+x*s*U+r*s*Z
    W=A+T-x*r*E+y*s*F
    S=x+y+r+s
    mats={7:A,13:T,15:W}
    def term(j,X,D,v,_):
        return v*b**j*power((x,y,r,s),X)*power((E,U,R,F,Z),D)
    def poly(P):
        return sum(q*b**int(k[9])for k,q in P.terms())
    B=(1-b)*(1-2*b)*(1-3*b)
    raw=B*sum(term(*t)for V in split60(c)[0].values()for t in V)/(A*T*W)
    P=sum(term(*t)/prod((mats[m]for m in I),start=Q(1))
          for (I,p,J),V in read(c).items()for t in V)
    for i in (0,1):
        H=s*(Z if i else U)
        def gram(e):
            P0,Q0=(H,(T-x*r*e-x*H)/r)if not i else ((T-x*r*e-r*H)/x,H)
            N=(W-T-A+x*r*e)/y
            R0=(A-x*r*e-x*y)/(y*r)
            M=1+e-R0
            return 4*s*e*P0+M*(s+P0-N)*(s*e+P0-Q0)-(s*e+P0-Q0)**2-s*M**2*P0-e*(s+P0-N)**2
        G=gram(E)
        d=(8*(gram(E+1)-gram(E-1))-gram(E+2)+gram(E-2))/12
        z=poly(alpha(c))*x*y*S if not i else 0
        for m,(f,q)in ibp(i,c).items():
            g=m*E**(m-1)*G+b*E**m*d if m else d
            z+=poly(f)*power((x,y,r),q)*g
        P+=z/(s*H*A*T*W)
    assert P==raw,(c,P-raw)
if __name__=='__main__':
    assert read(4)==independent()
    for c in (0,1,2,4):
        assert output(c)==read(c)
        for point in [(3,4,5,6,7,8,9,10,11,2),(7,3,12,2,9,14,1,3,3,'-1/9')]:
            check(c,point)
    print('OK')
