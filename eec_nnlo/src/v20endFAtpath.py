"""Extra pole on leg 3. Projective gauge with leg touching T set to 1."""
from v20endFApath import depth
from v20jetr import *
def probe(case,ext=True):
    x,C,U,V,H,W=ring().gens()[:6]
    f=1+V+H
    P=(U+V+U*V)
    Q=U*(1+V)
    p=H*P
    T=1+x
    L=[T,1+C,1+U,1+V,1+H,f,P,
       x*(1+V)+f,x*(1+V)*(1+H)+f*(1+H+C),
       T*Q+C*U,p+W*Q,(T+W)*Q+C*(1+U)*Q+p,T*Q+C*U+p,(T+W)*Q+C*U+p]
    L.append(1+H+C if not case else x*(1+V)*(1+H)+C*f)
    if ext:L.append((T+W)*Q+p)
    return L

def energycross(case,mode):
    x,A,q,r,v,s=ring().gens()[:6]
    if mode&4:r*=v
    y=v+r
    if mode&8:q*=y
    L=y+q
    h=y*(q+r)
    g=L*r
    p=1+x
    a,c=(A,1) if not mode&1 else (A*g,h)
    U,W=(g+A*h,g) if not mode&1 else (1+A,1)
    if mode&2:x=x*(c+a)
    p=1+x
    # x/(1+x) times ah/(1+ah)
    return [y,L,1+y,1+L,1+v,q+r,p,c+a,c*x+c+a,c*x+(c+a)*(1+p*y),
            c*x+(c+a)*p*y if not case else 1+p*y, U,
            U+(U*p)*L+x*W, U+(U*p)*v+x*W]

def lap(k=0):
    R,S,u,v,e,m,d=ring().gens()[:7]
    x=R*(1+v) if k&1 else R
    y=S*(1+u) if k&2 else S
    X=u*(1+y) if k&4 else u
    Y=v*(1+x) if k&8 else v
    a=x*(1+y+X)
    g=y*(1+x+Y)
    l=x*y
    F=a*g-l*l
    C=1+x+y+X*(1+x)+Y*(1+y)+e
    U=F*(e+m+d)+e*(g*m+a*d)+m*d*(e+a+g-2*l)
    return [U,C,1+x+y,1+x,1+y]

def cl2(case,k=0):
    r,R,u,v,t,Q=ring().gens()[:6]
    A=1+Q
    V=v*(u if k&1 else 1)+u
    S=t*(V if k&2 else 1)+V
    x=R*(r if k&4 else 1)+r
    D=r*V*(1+u)+u*(1+V)*(A+u)
    E=r*V*(1+u)+Q*u*(1+V) if case else r*V+u*(1+V)
    return [A,V,S,u+1,V+1,S+1,A+u,A+V,A+x+S,A+V+x,A+V+r,
        x,D,E]

def clust(case,kind=0):
    R,S,v,a,u,Q=ring().gens()[:6]
    # w=v/(1+v); v<S; S=v+s or v+s*(1+v); r'=R/(1+a), sigma=u/(1+u)
    V=1+v
    U=1+u
    H=V*U
    G=H-u*v
    K=H+u*v*Q
    M=V+v*Q
    if kind&1:S*=V
    if kind&2:S*=v
    S+=v
    r=R
    if kind&4:R=R*(1+a)
    if kind&8:a=a/V
    B=1+a if not kind&4 else 1
    D=r*G*K+u*M*H*B
    E=(r*K*(1+Q)+u*M*Q*B if case else r*G*(1+Q)+u*M*B)
    return [1+S,1+R+S,R,S,V,U,G,K,M,1+Q,1+S+S*Q,
      V+R,V*(1+a)+r,1+a,D,E]

def theta(case,k):
    x,y,a,b,t,s=ring().gens()[:6]
    h=1+t
    A=1+a
    B=1+b
    U=h+a
    V=h+b*t
    P=h+x*U
    S=s*U if k&1 else s*h
    if k&2:S*=x
    Y=x*y if k&4 else y
    Z=B*(P+S)+V*Y
    return [h,A,B,U,V,P+S+V*Y,B*P+V*Y,Z,1+x,1+x+Y,(1+Y if case else x+Y),S*A+x*U*a]

def radial(case,k):
    x,y,a,b,t,s=ring().gens()[:6]
    A=1+a
    B=1+b
    h=1+t
    U=1+a*h
    Z=t+b*h
    P=1+A*x
    v=x*y if k&1 else y
    S=s*x if k&2 else s
    if k&4:S*=A
    return [P,A,B,h,U,Z,P*Z+B*v*t,(P+S)*Z+B*v*t,P+B*v+S,
            1+x,1+x+v,(1+v if case else x+v),S*U+A*x*a*h]

def mix2(case,kind):
    x,y,a,b,t,s=ring().gens()[:6]
    h=1+t
    A=1+a
    k=a+x
    G=1+k
    B=1+b
    Z=t+h*b
    Y=y
    S=s
    P=h+k
    if kind&1:Y*=h
    if kind&2:Y*=G
    if kind&4:Y*=k
    if kind&8:Y*=A
    if kind&16:Y*=x
    if kind&32:Y*=t
    L=(P+Y)*A-a*G
    M=(P+Y)*A*k-a*P*G if case else h*a*G+k*A*Y
    return [h,A,k,G,B,P*(1+S)+B*Y,Z,P*Z+B*Y*t,P*(1+S)*Z+B*Y*t,S*A+a,P,L,M,P*A-a*G]

def mixpole(case,kind=0):
    x,y,a,b,t,s=ring().gens()[:6]
    # z=a/(1+a), eta=(a+x)/(1+a+x), y' physical.
    h=1+t
    A=1+a
    k=a+x
    P=1+k
    if kind&1:y=y*A
    B=1+b
    Z=t+h*b
    K=Z+B*y*t
    L=(h+k)*(1+y)*A-a*P
    M=k*A*(1+y)-a*P if case else h*a*P + k*A*(h+k)*y
    return [h,A,k,P,B,1+B*y+s,Z,K,K+s*Z,s*A+a,h+k,L,M,(h+k)*A-a*P]

def scaledpole(case,kind):
    x,y,a,b,q,s=ring().gens()[:6]
    A=1+a
    B=1+b
    h=1+q
    U=1+a*h
    Z=q+b*h
    if kind&1:a=a/h
    P=1+x
    def rational():
        pass
    # s=X/P*S and optionally y=X/P*Y or y=Y/P
    Y=x*y if kind&2 else y if kind&4 else y*P
    S=x*s
    L=x+A*(1+Y)
    M=(1+Y)if case else x+A*Y
    return [P,A,B,h,U,Z,P*Z+B*Y*q,(P+S)*Z+B*Y*q,P+B*Y+S,x+A,L,M,s*U+a*h]

def scaled(case,ext=True,kind=0):
    u,v,a,b,t,s=ring().gens()[:6]
    A=1+a
    B=1+b
    X=u*A if kind&1 else u
    R=v*B if kind&2 else v
    k=1+t
    x=1+a*k
    y=b*k+t
    L=[A,B,k,x,y,y+R*t,
       y*(1+s)+R*t,1+R+s,A*B+B*X+A*R*(1+X),A+X,A*B+A*R*(1+X) if case else B*X+A*R*(1+X),1+X]
    if ext:L+=[1+s]
    return L

def harmonic(case,ext=True,kind=0):
    u,v,a,b,t,s=ring().gens()[:6]
    # z=t/(1+t); H=(1+z*...): p=X*a*(1+t)/(1+a+a*t), r=R*t/(b+b*t+t).
    A=1+a
    B=1+b
    X=u*A if kind&1 else u
    R=v*B if kind&2 else v
    k=1+t
    x=1+a*k
    y=b*k+t
    L=[A,B,k,x,y,s*x+X*a*k,y*(1+X)+R*t,
       y*(1+X+s)+R*t,1+X+R+s,A*B+B*X+A*R,A+X,A*B+A*R if case else B*X+A*R]
    if ext:L+=[1+X+s]
    if kind&4:L+=[1+a+b]
    if kind&8:L+=[1+X]
    return L

def aligned(case,ext=True,variant=0):
    u,v,a,b,t,s=ring().gens()[:6]
    d=1+a
    A=a
    B=b
    if variant==0:
        # A=a/(1+b), B=b/(1+a)
        m=1+a+b
        x=d*(1+b+t*a)
        y=(1+b)*(b+t*d)
        # x,y correspond to d(1+b)*(1+A*t), d(1+b)*(B+t)
        G=m+(u*d+v*(1+b))*m
        p1=u*d*m*(1+b+t*a)-u*m*d*(1+b)
    return ()
def direct(case,ext=True,kind=0):
    x,y,a,b,q,s=ring().gens()[:6]
    u,v=x,y
    k=1-a*b
    L=[1-a,1-b,k,1+q,1+u+v,1+u,1+v if case else u+v,
       s*q+a*u*(1+q),q*(k+(1-b)*v+u)+a*u,
       q*(k+(1-b)*v+u+s)+a*u,
       q*(k+u+v+s)+a*u+b*q*q*v]
    if ext:L+=[q*(k+u+s)+a*u]
    return L
def align(case,ext=True,kind=0):
    u,v,a,b,t,s=ring().gens()[:6]
    m=1+a+b
    # A=a/(1+b), B=b/(1+a), AB=ab/((1+a)(1+b)).
    # physical u'=u, v'=v, x=u(1+b)/(1+b+at), r=v(1+a)t/(b+(1+a)t)
    # x+p=u(1+a), R=v(1+b)
    x=1+b+a*t
    y=b+(1+a)*t
    # p=u*a*(1+b+t*(1+a))/x
    z=1+b+t*(1+a)
    L=[m,1+a,1+b,x,y,z,1+u+v,1+u,1+v if case else u+v,
       s*x+u*a*z,y*(1+u*(1+a))+v*(1+a)*t,
       y*(1+u*(1+a)+s)+v*(1+a)*t,
       1+u*(1+a)+v*(1+b)+s]
    if ext:L+=[1+u*(1+a)+s]
    return L
if __name__=='__main__':
 for case in [0,1]:
    Z=getset(probe(case,True))
    MD=frozenset(range(6))
    print(case,depth(Z,MD))
    for j in MD:
        K=reduce1(Z,j)
        if K:print(j,len(K),depth(K,MD-{j}))
        else:print(j,'nonlinear')

def cross(case=0,external=True):
    u,v,a,b,q,s=ring().gens()[:6]
    W=1+q
    G=1+u*(1-a)+v*(1-b)
    p=a*u*W
    L=[1-a,1-b,W,s*q+p,G,q*G+p,q*(G+s)+p,
       q*(G+s+b*v*W)+p,1-a*b,1+(1-a*b)*(u+v),1+u*(1-a*b),
       1+v*(1-a*b) if case else u+v]
    if external:L+=[q*(1+u*(1-a)+s)+p]
    return L
