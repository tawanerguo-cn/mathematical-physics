"""Independent d-dimensional projector algebra, insertion series and bare Laurent table."""
from pathlib import Path
from mpmath import mp
import sympy as s
import json
from ca3 import laurent
root=Path(__file__).resolve().parents[1]

def check():
    e,D,f,d=s.symbols('e D f d')
    # Trace(r A e L e C)/4, A=L+k, C=L-l. D=L^2 and f=(k+l)^2.
    rA=rC=-D-f/2
    rL=-D
    AL=LC=D/2
    AC=-f/2
    eL2=-(D+D*D/f)/(d-2)
    T=s.Poly(s.cancel(4*(rA*LC-rL*AC+rC*AL+2*eL2*(rA+rC))/(D*f)),D)
    triangle=-sum(T.nth(i)*v for i,v in enumerate([1,-f/2,d*f*f/(4*(d-1))]))
    bubble=-2*(d-2)/(d-1)
    assert s.cancel(triangle+bubble-2*(d-4)/((d-1)*(d-2)))==0
    # Gamma(1+a e) to first order with MS-bar gamma_E factors already canceled.
    k=s.cancel((-(triangle+bubble)/(2*e*(1-2*e))).subs(d,4-2*e))
    splitting=-2*k/(2-2*e)*(1+2*e)*(1-e/3)
    assert s.series(splitting,e,0,2).removeO()==-s.Rational(1,3)-19*e/9
    return dict(triangle=s.sstr(s.factor(triangle)),bubble=s.sstr(bubble),k=s.sstr(s.series(k,e,0,2)),splitting=s.sstr(s.series(splitting,e,0,2)))

if __name__=='__main__':
    tab=json.loads((root/'results/ibp_three.json').read_text())['points']
    base=json.loads((root/'results/ca3_checks.json').read_text())['data']
    result=dict(projector=check(),units='CF CA TF nf, a_s^3, dz, sigma0, CDR, mu=Q, bare qqgg triangle + bubble only',
        ordering=['eps^-1','eps^0'],points={})
    mp.dps=36
    for row in base:
        z=row['z']
        p,c=laurent(z)
        v=tab[z]['A_over_CF_eps012']
        assert abs(c-mp.mpf(row['values'][4])-mp.mpf(v[1])/6)<mp.mpf('1e-29')
        result['points'][z]=[str(p),str(c)]
        print(z,mp.nstr(p,16),mp.nstr(c,16))
    (root/'results/ca3_laurent.json').write_text(json.dumps(result,indent=2)+'\n')
