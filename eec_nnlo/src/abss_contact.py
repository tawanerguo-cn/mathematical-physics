"""MS-bar secondary-current part, fixed zero-angle and back contact terms.
All transforms below are Laurent coefficients derived from the source and radial moments.
"""
from pathlib import Path
import json
import sympy as s
import endpoints as ep
R=s.Rational
pi=s.pi
z2,z3,z4=map(s.zeta,(2,3,4))
t,L=s.symbols('t L')
ROOT=Path(__file__).resolve().parents[1]
def tr(f):
    return f.series(t,0,4).removeO().expand()
def symbolic():
    # Near p=2+t. J,K,H at p=1+t, F=pi/sin(pi*(1+t)).
    J=z2*t+2*z3*t*t
    K=-z3*t-5*z4*t*t/4
    H=-z2-z3*t-7*z4*t*t/4
    F=-1-z2*t*t  # scaled by t
    p=1+t
    def rec(A,B,C):return tr(((2*p-1)*(2*C+B)-(p-1)*A)/p)
    J=rec(t*J.subs(t,-t),t*J,F)
    K=rec(t*K.subs(t,-t),t*K,t*H)
    H=rec(t*H.subs(t,-t),t*H,1/p-t*H)
    F=-F
    p=2+t;l=p*(p-1)
    V2=tr(1/(3+t));V3=tr(t/(l-6))
    S=tr(-t*(2+z2)-K-3*J/2-H-3*F/2-3*V2+3*V3/2-3*t/(2*l))
    B=tr(2*l*S+27*V2-81*V3)
    # D(-t)=1/t²-Z2/2-3 Z3 t/2. D(3+t)=Z2/2-3/4+(7/4-3 Z3/2)t.
    base=tr(4*(1+t*t*(-z2+R(3,4))-R(7,4)*t**3)/(3*(2*p-1)))
    I=base
    P=tr((base-t*t*64/27)/(4*(4*l-3)))
    for k,a,b,c,d in [(2,8,-8,-1,-R(1,4)),(3,R(88,15),8,-R(11,45),-R(37,108))]:
        V=-V2 if k==2 else -V3
        I+=tr(t*V*b/4+V*V*((2*k-1)*a)/8)
        P+=tr(t*V*d/4+V*V*((2*k-1)*c)/8)
    # At p=1, only the scalar kernel survives
    I1=R(4,3)*(z2-1)
    for k,a,b in [(2,8,-8),(3,R(88,15),8)]:
        u=s.Integer(k*(k-1))
        I1+=b/(4*u)+(2*k-1)*a/(8*u**2)
    c=tr((1-z2*t*t+2*z3*t**3)*(1+t)/(2*(1+2*t)))
    results={}
    for name,U,V in [('tree',t/2,t*l),('radiative',S,B),('difference',S-3*t/4,B-3*t*l/2)]:
        first=s.expand(I1*{ 'tree':R(1,2),'radiative':R(3,4),'difference':0}[name]/3)
        H=tr(c*(tr(I*U+P*V)+3*first*t**3)/3)
        small=[-H.coeff(t,2),-H.coeff(t,1),-H.coeff(t,0)/2]
        results[name]=dict(small=small,FP=H.coeff(t,3),z_moment=first)
    assert results['tree']['small']==[R(14,225),-R(7,120),0]
    return results

def combine(ss,L=0):
    A=ep.coefficients(1)
    B=ep.coefficients(2)
    factor=4*z3-R(35,12)-L
    def f(a,b):return s.expand(factor*s.expand(a).coeff(ep.CF)+R(3,2)*s.expand(b).coeff(ep.CF).coeff(ep.F))
    k=ss['difference']
    # Integral of PS difference and first moment from longps_delta
    ps0,ps1=-R(135,64),-R(3,2)
    assert k['z_moment']==0
    v1=f(A['v1'],B['v1'])-ps1
    v0=f(A['v0'],B['v0'])-(ps0-ps1)-k['FP']
    def tower(side,d):
        a,b=A[side],B[side]
        return [s.expand(f(x,y)+h) for x,y,h in zip(a+[0]*6,b+[0]*6,d)]
    return dict(small=tower('small',k['small']),back=tower('back',[0]*6),v0=s.expand(v0),v1=s.expand(v1),total=f(A['total'],B['total']))

if __name__=='__main__':
    ss=symbolic()
    ans=dict(SS=ss,all_at_Q=combine(ss),all_scale=combine(ss,L))
    print(ans)
    (ROOT/'results/abss_contact.json').write_text(json.dumps(ans,indent=2,default=str)+'\n')
