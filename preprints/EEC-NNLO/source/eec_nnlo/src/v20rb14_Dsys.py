"""Couple the four D moments to seven 7+13 and three elementary moments."""
from v20rb14_six import *
from v20rb14_D import direct

def basisD(h,params,N):
    p,u,v,dd=params
    P=2*h+1+p
    A=h+u;D=h+v;d=3*h+dd
    K=P-1;T=K+P;S=A+D
    spec=(p-1,p,1,u,v,dd)
    F=fundamental(h,spec,N)
    E=eye(14)
    Z=[Mat([q])for q in E.tolist()]
    R=face_seed(h,spec)
    y=B(A,D)/B(h,h)
    b1=R*(Z[0]+Z[1]/T)
    b0=R*(T-1)*Z[0]/T
    b2=R*(T-1)/(T-2)*(Z[0]+Z[1]*(1/T+1/(T-1))+Z[2]/(T*(T-1)))
    f1=Z[3];u1=Z[4]
    f0=f1+u1/K
    u0=u1+Z[5]/K
    f2=Z[6];u2=(K-1)*(f1-f2)
    c0=Z[8]/(P-1)
    sr1=(A+d)*f1+u1-b1
    sr0=(A+d)*f0+u0-b0
    H1=(P-1)*(f2-f1)-u2+u1
    H0=(P-1)*(f1-f0)-u1+u0
    U=b1-b0+(1-d)*(f1-f0)
    m=P-2;alpha=d+P-1
    def res(x):
        L=1-x
        out=Mat(14,14)
        for i in range(6):
            for j in range(6):
                out[i,j]=L*F.A[i,j]-x*F.B[i,j]
        c1=c0+(L*Z[7]-d*L*Z[9])/((P-1)*(P-2))
        rows=[L*b2+(K-1-x-L*d)*f2-(K-1)*f1,
              0*Z[7],L*Z[7]-(x+d*L)*Z[8],L*Z[7]-(x+(d+1)*L)*Z[9]]
        r1=sr1-A*y*c1
        r0=sr0-A*y*c0
        v0,v1,w0,w1=Z[10:]
        rows.extend([
          (A+x*alpha)*v0+x*((P+D-alpha-1+m)*w0-m*w1)-r1,
          x*m*v0+(A+x*(alpha-m-d))*v1+x*(P+D-alpha-1+d)*w1-r0+x*U,
          (A+alpha)*v0+((P+D)*x-alpha-1+m)*w0-m*w1-r1+H1,
          m*v0+(A+alpha-m-d)*v1+((P+D)*x-alpha-1+d)*w1-r0+H0+U])
        for i,row in enumerate(rows,6):
            if i>=10:row-=P*x*Z[i]
            for j,z in enumerate(row.entries()):out[i,j]=z
        return out
    M0=res(0);M1=-res(1)
    total=Mat(14,1)
    for branch,s in enumerate((C(0),A)):
        scale=C(1)if not branch else ((-s).gamma()*(P+s).gamma()*P.rgamma()*(1+s).gamma()
            *T.gamma()*(T+s).rgamma()/B(A,D))
        phi=scale*R;g=scale*T/(T+s)
        J=phi*gauss(K,1+s,T+s).beta(1,d+s,N)
        V=phi-(d+s)*J;W=-K*(1+s)/(T+s)*phi-(d+s)*V
        J2=phi*(T+s-1)/(T-2)*gauss(K-1,1+s,T+s-1).beta(1,d+s,N)
        rows=[g,s*g,s*s*g,J,V,W,J2]
        rows+=[0,0,0]if branch else[1,1/d,1/(d+1)]
        for k,l in ((1,1),(1,0),(0,2),(0,1)):
            if branch:
                r=d+P+A-k
                Fq=tensor(gauss(1+A,1-P,2+A).flip(),gauss(d,r,r+1))
                coef=-P*B(-A,P+1+A)/B(h,h)/(A+1)/r
                rows.append(coef*Fq.beta(P-k-l,d+A+1+C('1e-74'),3*N))
            else:
                w=2*P+1-k-l
                first=gauss(P-l,1,w).beta(1,d,N)/(w-1)
                last=sum(comb(l,i)*B(C(i+1),P-k-i)/(d+i)for i in range(l+1))
                rows.append(y*(first-last))
        t=Mat([[z]for z in rows])
        err=(M0-E*s)*t
        assert max(abs(z)for z in err.entries())<R0('1e-24'),err.str(8)
        t*=half**s
        total+=t
        for i in range(1,2*N):
            t=(((i+s)*E-M0).solve((((i-1+s)*E-M0-M1)*t)/2)).mid()
            total+=t
    return Sys(M0,M1,total)

if __name__=='__main__':
    ctx.prec=580
    h0=5.375
    m=basisD(C(h0),(0,-1,0,0),240)
    for x in (.21,.5,.71):
        U=m.values([str(x)],175,True)[str(x)]
        t=direct(h0,x,65)[0]
        print(x,[(float(U[i+10,0].real)/(1-x)/t[i]-1)for i in range(4)])

