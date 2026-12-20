"""Neutralino QCD-only reference antenna from hep-ph/0501291."""
from v12pair import pair,prod,tr,emit,L,power,k,b,q,g,a,F,C,f,s,Z,V,p,e,u,json,root
from v11inclusive import simplex,pol
from v12gg import coeffs
from functools import lru_cache
R=s.Rational

@lru_cache(None)
def trees():
    # x=s34, y=s13, z=s14
    def integ(i,j):
        def I(x,y,z):return simplex((1+x,1+i),(1+y,1+j),(1+z,1))
        h=1+b
        inv=sum((-b)**t for t in range(5))
        yz=I(0,1,0)+I(0,0,1)
        G=I(-1,-1,1)+I(-1,1,-1)+h*(I(1,-1,0)+I(1,0,-1)+yz)/2
        G+=I(-1,1,1)+(3-inv)*I(0,0,0)
        D=I(-1,2,0)+I(-1,0,2)+2*b*inv*I(-1,1,1)+yz
        return pol(G),pol(D)
    return (*integ(0,0),*integ(1,0),*integ(0,1))

def rr():
    # (5.8) and (5.9) with n_f/N -> 2*f*(CA-2*CF)
    t=C*C*(5/(2*e**4)+37/(4*e**3)+(R(398,9)-11*p/3)/e**2+
           (R(28319,144)-55*p/4-188*u/3)/e)
    t+=2*C*f*(-5/(6*e**3)-17/(4*e**2)+(-R(2239,108)+5*p/4)/e)
    t+=2*f*(C-2*F)*(1/(6*e**3)+35/(36*e**2)+(R(1045,216)-p/4)/e)
    return (t*b**4).subs({p:6*Z,e:-b,u:V}).expand()

def rv():
    # (5.1),(5.2)
    t=C*C*(-9/(2*e**4)-56/(3*e**3)+(-R(1835,36)+71*p/12)/e**2+
           (-R(20977,108)+209*p/12+72*u)/e)
    t+=2*C*f*(4/(3*e**3)+20/(9*e**2)+(R(275,36)-7*p/9)/e)
    t+=2*C*f*(2/(3*e**3)+67/(18*e**2)+(R(326,27)-8*p/9)/e)
    t+=2*f*(C-2*F)*(-1/(6*e**3)-35/(36*e**2)+(-R(509,108)+p/4)/e)
    t-=4*f*f/(9*e**2)
    return (t*b**4).subs({p:6*Z,e:-b,u:V}).expand()

def compare():
    from v12pair import beta

    G,D,Gx,Dx,Gy,Dy=trees()
    W=C*C*(Gx+2*Gy)+f*((2*F-C)*Dx+2*C*Dy)
    X=power(L)
    d=C*g+f*a
    I=prod(k,2*C*X+b*(C*q+d))
    dR=(C*q+2*d)*C*G+(C+2*F)*q*f*D
    ins=prod(k,k,X,tr(X*tr(W))+b*tr(dR))
    dr=tr(prod(X,X,rr())-ins+prod(I,I)/2)
    avg=tr((pair(True)[0].subs(F,C)+pair(False)[0])/2)
    vr=prod(X,C*(-2+10*b/3+7*Z*b**2-b**3*(-2+14*V/3))-2*b*f/3)
    virt=prod(X,X,rv())+prod(beta*b/2,X,1-X,k,C*G+f*D)
    dv=tr(virt+ins-prod(I,vr+I))
    avgv=tr((pair(True)[1].subs(F,C)+pair(False)[1])/2)
    return dr,avg,dv,avgv

def main():
    from v5cp import C40,D40,D as D30
    from v11inclusive import T
    G,D,Gx,Dx,Gy,Dy=trees()
    values={'R_A':G,'R_f':D,'W_AA':Gx+2*Gy,'W_Af':2*Dy-Dx,'W_Ff':2*Dx,
            'Gx':Gx,'Gy':Gy,'Dx':Dx,'Dy':Dy}
    series={key:coeffs(pol(k*x)) for key,x in values.items()}
    # (4.6), (4.11)
    assert series['R_A']==[2,R(10,3),R(34,3)-7*Z,R(209,6)-35*Z/3-50*V/3,
                           R(421,4)-119*Z/3-250*V/9-71*T/8]
    assert series['R_f']==[0,-R(2,3),-2,-6+7*Z/3,-18+7*Z+50*V/9]
    def convert(x):return s.expand(x.subs({e:-b,p:6*Z,u:V}))
    assert not s.expand(convert(b**2*D30(0)).subs(Z**2,5*T/2)-pol(k*G))
    assert not tr(convert(b**4*D40(0))-rr().coeff(C,2))
    dr,avg,dv,avgv=compare()
    # Half the two-primary-leg exchange term, continued to an adjoint radiator.
    half_exchange=prod(power(L)**2,convert(4*F*(F-C/2)*b**4*C40(0)).subs(F,C))
    assert not tr(dr-avg+half_exchange)
    assert not tr(dv-avgv)
    assert not tr(dr-avg+b**3*C**2*(R(13,16)-3*Z/4+V/2))
    result=dict(scope='QCD-only neutralino decay. L=log(S), S=P^2/Q^2. R,W at S=1 include k.',
        epsilon_powers=[-2,-1,0,1,2],coefficients=series,
        pole_powers=[-4,-3,-2,-1],Dr=emit(dr),Dv=emit(dv),Dr_minus_average=emit(dr-avg),
        half_exchange=emit(half_exchange),Dr_after_exchange_removal=emit(dr-avg+half_exchange),
        Dv_minus_average=emit(dv-avgv))
    print(result)
    (root/'results/v12gluino.json').write_text(json.dumps(result,indent=2,default=str)+'\n')
if __name__=='__main__':
    main()
