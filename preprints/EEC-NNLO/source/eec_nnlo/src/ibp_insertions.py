"""Cross-check all poles using two-leg RV+RR inclusive antennae, IR Z and Catani."""
import json
import sympy as s
from ibp_de import OUT,e
from ibp_poles import C,F,f,beta

p,u,ell=s.symbols('pi2 zeta3 ell')
K=(s.Rational(67,18)-p/6)*C-10*f/9
gq=(-s.Rational(3,2)+2*p-24*u)*F**2+(-s.Rational(961,54)-11*p/6+26*u)*F*C+(s.Rational(130,27)+2*p/3)*F*f
gg=(-s.Rational(692,27)+11*p/18+2*u)*C**2+(s.Rational(256,27)-2*p/9)*C*f+4*F*f
N,n=s.symbols('N nf')
rep={C:N,F:(N**2-1)/(2*N),f:n/2}
R=s.Rational

def logz(nq,ng,L):
    S=nq*F+ng*C
    c=nq*3*F/2+ng*beta/2
    J=L-c
    return -S/e**2+J/e,3*S*beta/(8*e**3)-(K*S+beta*J)/(4*e**2)+(K*L/2+(nq*gq+ng*gg)/8)/e

def poles(expr):
    q=s.expand(expr)
    return [s.factor(q.coeff(e,i)) for i in range(-4,0)]

def antenna_qq():
    # hep-ph/0403057 (4.6),(4.34),(4.49)-(4.53). T^(2) factored.
    # Replace the nf piece of (4.34) by hep-ph/0505111v3 (5.20), also fixed by the UV counterterm.
    t=N-1/N
    h=t*(-4+7*p/12+e*(-8+7*p/8+7*u/3))
    rv=t*(N*(-5/(4*e**4)-67/(12*e**3)+(-R(141,8)+13*p/8)/e**2+(-R(1481,24)+107*p/18+55*u/3)/e)
        +1/N*(1/e**4+3/e**3+(R(93,8)-4*p/3)/e**2+(R(79,2)-15*p/4-53*u/3)/e)
        +n*(1/(3*e**3)+1/(2*e**2)+(R(19,12)-7*p/36)/e))
    rr=t*(n*(-1/(12*e**3)-7/(18*e**2)+(-R(407,216)+11*p/72)/e)
        +1/N*(R(13,16)-p/8+u/2)/e
        +N*(3/(4*e**4)+65/(24*e**3)+(R(217,18)-13*p/12)/e**2+(R(43223,864)-589*p/144-71*u/4)/e)
        +1/N*(-1/(2*e**4)-3/(2*e**3)+(-R(13,2)+3*p/4)/e**2+(-R(845,32)+9*p/4+40*u/3)/e))
    return h,rv,rr

def antenna_gg():
    # hep-ph/0502110 (3.3),(5.1)-(5.2),(5.9)-(5.11). T^0 factored.
    h=2*N*(7*p/12+e*(-1+7*u/3))
    rv=N**2*(-9/(2*e**4)-121/(6*e**3)+(-R(170,3)+71*p/12)/e**2+(-R(23195,108)+341*p/18+72*u)/e)
    rv+=N*n*(2/e**3+11/(3*e**2)+(R(37,3)-7*p/6)/e+4/(3*e**3)+25/(3*e**2)+(R(805,27)-16*p/9)/e)
    rv+=n/N*(-1/(3*e**3)-41/(18*e**2)+(-R(325,27)+p/2)/e)+n*n*(-4/(9*e**2)-7/(9*e))
    rr=N**2*(5/(2*e**4)+121/(12*e**3)+(R(436,9)-11*p/3)/e**2+(R(23455,108)-1067*p/72-379*u/6)/e)
    rr+=N*n*(-3/(2*e**3)-155/(18*e**2)+(-R(523,12)+79*p/36)/e)
    rr+=n/N*(1/(3*e**3)+41/(18*e**2)+(R(1327,108)-p/2)/e)
    rr+=n**2*(1/(9*e**2)+7/(9*e))
    return h,rv,rr

def twolegs(nq,ng,inputs):
    h,rv,rr=inputs
    q,l=logz(nq,ng,0)
    q=q.subs(rep)
    ins=rv+rr+q*q/2+q*h
    return {'J2_inclusive':poles(ins),'residual':poles(ins+l.subs(rep))}

def catani_H():
    # hep-ph/0112081 (4.9),(4.10), expressed in CF, CA and TF*nf
    Hq=F*C*(13*u/2+R(245,216)-23*p/48)+F**2*(-6*u-R(3,8)+p/2)+F*f*(p/12-R(25,54))
    Hg=C*C*(u/2+R(5,12)+11*p/144)-C*f*(R(116,54)+p/36)+F*f+20*f*f/27
    Hg_paper=N*N*(u/2+R(5,12)+11*p/144)+5*n*n/27+N*n*(-p/72-R(89,108))-n/(4*N)
    Hq_paper=N*N*(7*u/4+R(409,864)-11*p/96)-u/4-R(41,108)-p/96+(-3*u/2-R(3,32)+p/8)/N**2
    Hq_paper+=(p/48-R(25,216))*(N**2-1)*n/N
    assert s.cancel(Hg.subs(rep)-Hg_paper)==s.cancel(Hq.subs(rep)-Hq_paper)==0
    return Hq,Hg

def operators():
    # Compare insertion 1606.03453v2 (4.26)-(4.29) with independent IR anomalous dimensions.
    nq,ng=2,1
    q,l=logz(nq,ng,ell)
    Hq,Hg=catani_H()
    Hg_1606=C*C*(u/2+R(5,12)+11*p/144)-C*f*(R(205,54)+p/36)-F*f+20*f*f/27
    r0,r1,h0,h1=s.symbols('r0 r1 h0 h1')
    I=-q+r0+r1*e
    norm=1-p*e**2/12
    def insertion(Hg_used,common):
        I2=I.subs(e,2*e)
        if common: I2+=(2*F+C)*p/16
        return norm/(2*e)*((beta+2*e*K-e**2*beta*p/4)*I2-beta*I-norm*(2*Hq+Hg_used))
    h=h0+e*h1
    V=q+h
    VV=q**2/2+l+q*h
    def error(Hg_used,common):
        return poles(VV+insertion(Hg_used,common)+I*V+I**2/2)
    return {'Hq_0112081':Hq,'Hg_0112081':Hg,'Hg_1606_minus_Hg_0112081':s.factor(Hg_1606-Hg),
            'literal_1606_residual':error(Hg_1606,False),
            'Hg_0112081_only_residual':error(Hg,False),
            'common_prefactor_only_residual':error(Hg_1606,True),
            'Hg_0112081_and_common_prefactor_residual':error(Hg,True),
            'J2_matched':poles(insertion(Hg,True))}

def main():
    result={'ordering':['eps^-4','eps^-3','eps^-2','eps^-1'],
            'qqbar_0403057_literal_minus_0505111':(N-1/N)*n*(R(19,2)-R(19,12))/e,
            'qqbar':twolegs(2,0,antenna_qq()),'gg':twolegs(0,2,antenna_gg()),'qqg':operators()}
    print(result)
    assert not any(result['qqbar']['residual']+result['gg']['residual']+result['qqg']['Hg_0112081_and_common_prefactor_residual'])
    (OUT/'ibp_insertions.json').write_text(json.dumps(result,default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
