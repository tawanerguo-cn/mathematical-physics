"""Seven-state rational system for the 7+12+5 inner angular average."""
from v20rb7_extra12 import *
from v20rv_fuchs import eye
from flint import acb_poly as AP

def differential(P,nu,S):
    # Columns G1,G2,G3,C1,C2,1,E; M(t)=A+t/(t-1) B, E=G_1^1.
    e=[Mat([r])for r in eye(7).tolist()]
    g,v,w,c,d,u,f=e
    def mat(t):
        t=C(t)
        g1=((2*S+t*(1-S))*g-t*(nu+S)*v+t*(2*P-3-nu)*w+(t-2)*c+t*d)/(2*(1-t))
        g2=g1+((1-S)*g-(nu+2)*v+c)/2
        g3=g2+((2-S)*v-(nu+3)*w+d)/2
        c1=((nu+1-P*t)*c-u)/(t-1)
        c2=c1+c-(nu+2)*d
        f1=((nu+1-P-t)*f-(nu+1-2*P)*g+g2-g1+P*(v-g))/(t-1)+g2+P*v
        return Mat([r.entries()for r in (g1,g2,g3,c1,c2,0*u,f1)])
    A=mat(0)
    B1=(mat(-1)-A)*2
    return A.mid(),B1.mid()

def inner48(P,nu,S,N):
    A,V=differential(P,nu,S)
    # x=t/(t-1) gives d/dx residues A,-A-V.
    I=eye(7);A1=-A-V
    a=1/(nu+1);d=a/(nu+2);e=2*d/(nu+3)
    y=B(P+S,-S)*B(1+S,nu+1+S)
    y2=y*(1+S)/(nu+2+2*S)
    y3=y2*(2+S)/(nu+3+2*S)
    out=Mat(7,1)
    for alpha,col in ((C(0),[a/S,d/S,e/S,a,d,1,a/S]),(S,[y,y2,y3,0,0,0,y])):
        v=Mat([[q]for q in col])*half**alpha
        assert max(abs(q)for q in (A*v-alpha*v).entries())<R('1e-30')
        out+=v
        for m in range(1,2*N):
            v=(((m+alpha)*I-A).solve(((m+alpha-1)*I+V)*v)/2).mid()
            out+=v
    return Sys((-A-V).mid(),V,out.mid())

if __name__=='__main__':
    ctx.prec=255
    h=C('1.043').mid();P=2*h-1;nu=4*h;S=2*h-3
    base=inner48(P,nu,S,128)
    print([v.str(14)for v in base.v.entries()])
    from scipy.integrate import quad
    from scipy.special import hyp2f1
    # Check using positive exponents.
    h=C('1.83').mid();P=2*h-1;nu=4*h;S=2*h-3
    base=inner48(P,nu,S,128)
    p,v,b=map(lambda z:float(z.real),(P,nu,S))
    def G(r):
        g=r*(1-r)
        k=g/(1+r*r)
        return ((1-r)**v/(1+r)**p)*hyp2f1(p,1,p+b+1,1/(1+k))/(p+b)
    for i,fn in enumerate([G,lambda r:r*G(r),lambda r:r*r*G(r),lambda r:(1-r)**v/(1+r)**p,lambda r:r*(1-r)**v/(1+r)**p,lambda r:1,lambda r:G(r)/(1+r)]):
        print(i,base.v[i,0].str(14),quad(fn,0,1)[0])



