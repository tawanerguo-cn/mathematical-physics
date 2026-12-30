"""Check all Abelian poles before the angular projection, allowing arbitrary hard inputs."""
from ibp_insertions import antenna_qq,logz,F,C,f,N,n,e,p,u,s,poles
from pathlib import Path
import json
def check():
    def strip(poly):
        y=s.expand(s.cancel(poly.subs(n,0)/(N-1/N))).xreplace({1/N:C-2*F,N:C})
        return s.expand(2*y).coeff(F)
    L,h0,h1,t0,t1,t2,t3,w0,w1=s.symbols('L h0 h1 t0 t1 t2 t3 w0 w1')
    t=t0+t1*e+t2*e**2+t3*e**3
    h=h0+h1*e
    q,l=[s.expand(x).subs({F:1,C:0,f:0}) for x in logz(2,1,2*F*L)]
    _,rv,rr=antenna_qq()
    def scale(j):return sum((-j*e*L)**i/s.factorial(i) for i in range(4))
    V2=-2/e**2-3/e-8+7*p/6+e*(-16+7*p/4+14*u/3)
    hard_difference=s.expand(q-scale(1)*V2)
    assert poles(hard_difference)==[0]*4
    ins=(2/e**2+3/e)*scale(1)
    transfer=w0/e**2+w1/e
    RR=strip(rr)*scale(2)*t+transfer
    RV=strip(rv)*scale(2)*t+ins*(h+hard_difference*t)-transfer
    VV=(q*q/2+l)*t+q*h
    total=poles(RR+RV+VV)
    assert total==[0]*4
    return dict(scope='Before dz and common phase, arbitrary T, hard, log H and transfer. Algebraic only.',
                powers=[-4,-3,-2,-1],**{k:list(map(str,poles(v))) for k,v in [('RR',RR),('RV',RV),('VV',VV)]},sum=list(map(int,total)))
if __name__=='__main__':
    data=check()
    print(data['sum'])
    (Path(__file__).resolve().parents[1]/'results/v11identity.json').write_text(json.dumps(data,indent=1)+'\n')
