"""Pointwise Gram subtraction, scalar master weights and scaleless subtraction."""
from v20endFAJ7red import groups,read,output,Q
from v20endFAJ7safe import subtract
from math import prod

def evaluate(X,P):
    return prod((x**h for x,h in zip(X,P)),start=Q(1))
def check(c,point):
    x,y,r,s,E,U,R,F,Z,b=map(Q,point)
    J=x+y+r
    H=s*U
    L=s*Z
    N=s*F
    a=x*r*E+x*y+r*y*R
    t=x*r*E+x*H+r*L
    w=a+t-x*r*E+y*N
    m=1+E-R
    def gram(v):
        return 4*v*E*H+m*(v+H-N)*(v*E+H-L)-(v*E+H-L)**2-v*m**2*H-E*(v+H-N)**2
    dg=(gram(s+1)-gram(s-1))/2
    q=(-2*(1+b)*(b**2-b+2),(1+b)**3,Q(0))[c]
    C=[-q*(y*r/(x*E)+r/R),q*y/E]
    factor=(-(4+8*b)*gram(s)+b*(J+s)*dg)
    M=(C[0]/H+C[1]/L)*factor+q*b*y*s**2*(1/H+R/L)
    def term(j,X,D,v):
        return v*b**j*evaluate((x,y,r,s),X)*evaluate((E,U,R,F,Z),D)
    raw=sum(term(j,X,D,Q(n,d))for col,j,X,D,n,d in groups()[61][-1]if col==c and min(D[1],D[4])<0)
    def reduced(tab):
        masses={7:a,13:t,15:w}
        return sum(term(j,X,d,v)/(prod(masses[k] for k in I)*J**len(B))
                   for (I,p,B),V in tab.items()for j,X,d,v,_ in V)
    V=read(c)
    assert ((4+7*b)*raw+M)/(J*a*t*w)==reduced(V)
    V0={k:Y for k,Y in V.items()if k[0]==(7,15) and 4 in k[1]}
    free=sum(term(j,X,d,v)/(a*J**2*s*U)for Y in V0.values()for j,X,d,v,_ in Y if X[2]-sum(d)==-1)
    assert reduced(V0)==reduced(subtract(V0))+free
if __name__=='__main__':
    for c in range(3):
        assert read(c)==output(c)
        for point in [(3,4,5,6,7,8,9,10,11,2),(7,3,12,2,9,14,1,3,3,'-1/9')]:
            check(c,point)
    print('OK')
