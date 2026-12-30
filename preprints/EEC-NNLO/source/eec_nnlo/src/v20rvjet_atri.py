"""The eikonal one-mass triangle N=01311 via energy coordinates a,d."""
from v20rvjet_aan import *
Ltu=(1,0,1,0,-1)
Mt=(0,0,0,0,-1)
@lru_cache(None)
def gauss_line(j,m0):
    # F(1-m0+f*b,m0-f*b;1+b;tu).
    f=1-3*j
    a=f*b;p=-f*b
    Y=base(0);Z=shift(base(1),c=b)
    assert m0<=0
    for i in range(1-m0):
        y=mix(Y,shift(Z,c=1/a))
        z=mix(Z,shift(Y,Ltu,p),shift(Z,Ltu,(a+p)/a),shift(Z,Mt,-b/a))
        Y,Z=y,z;a+=1
    for i in range(-m0):
        y=mix(Y,shift(mix(shift(Z,(0,0,0,0,1)),shift(Y,(1,0,1,0,0),-a)),c=1/(1+b-p)))
        z=shift(mix(Y,shift(y,c=-1)),c=p-1)
        Y,Z=y,z;p-=1
    return Y
@lru_cache(None)
def hx(n,flip):
    z=Tm if flip else T
    w=T if flip else Tm
    Y=shift(base(0),times(z,-1))
    for k in range(n):
        Y=shift(mix(Y,shift(base(1),c=-1)),times(w,-1),(k+1+b)/(1+k))
    return Y
def tri_system(j,flip):
    f=1-3*j;I=s.eye(4);g=s.eye(2)
    G,H=angle((f,-f))
    A=s.Matrix([[1,0],[0,0]])
    B=s.Matrix([[-1,1],[0,0]])
    if flip:A,B=B,A
    T0=I*(4-3*j)+kron(g,G)+kron(A,g)
    T1=I*5+kron(B,g)
    U0=I*(1+3*j)+kron(g,G)
    U1=I*6
    U2=I*(-8)+kron(g,H)
    U=U0,U1,U2
    F=s.diag(T0,T0-U0-U1),s.diag(T1,T1+U1+U2)
    bnd=reg(gamma(((1,1),(1,-1)))[1])
    init=[s.Matrix([int(i==0)if flip else bnd[i],0,int(i==0),0])for i in range(N+1)]
    return U,push(U,F),init

def tri():
    n,Gn=norm();tab=defaultdict(dict)
    for (E,M),terms in bank().items():
        if M!=(0,1,3,11):continue
        for (core,k,X,Z,A,nu,eta),poly0 in terms:
            p,q,r=core
            assert min(q,r)>=0 and eta==(0,)and A==1 and nu[0]==0
            if not k:continue
            assert k==1
            z=nu[1]
            # B(nu2+b,z+b) B(1+z,b) = Gamma(nu2+b)Gamma(1+z)Gamma(b)/((z+b)Gamma(nu2+z+2b)).
            g,G=gamma(((1,-1),(nu[2],1),(1+z,0),(0,1)),((nu[2]+z,2),))
            g=g/(z+b)
            p-=1
            x,y,w=X;x+=p+q;y+=p+r;w+=q+r
            for det in range(3):
                j=int(det!=0);flip=det==2
                a0=x+int(det!=2);d0=y+int(det!=1);e0=w+j
                if flip:a0,d0=d0,a0
                f,h=(r,q)if flip else(q,r)
                for o in range(h+1):
                    k0=h-o
                    x1=a0+o+k0;y1=d0+o-h;r1=e0+k0-h
                    m0=-f-k0
                    X1=2+x1
                    Y1=2+y1-m0
                    R1=1+r1+m0
                    V1=-m0;W1=-Z[2]-2+m0
                    P=X1+R1+V1;Q0=X1+Y1+W1;D=-X1-Y1-R1-V1-W1
                    pow=(Y1-1,P-1,R1-1,Q0-1,D)
                    ga,H=gamma(((m0,3*j-1),(1-m0,1-3*j)))
                    val=n*g*ga*scalar(poly0)*comb(h,o)*sign(h)
                    for (df,l),D0 in hx(z,flip).items():
                        for (dz,i),K in gauss_line(j,m0).items():
                            put(tab[j,flip],(add(pow,add(df,dz)),2*l+i,combine(Gn,G,H)),D0*K*val)
    return newfinish(tab,tri_system)
if __name__=='__main__':save('tri',tri())
