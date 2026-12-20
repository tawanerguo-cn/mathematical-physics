"""Bare small-angle gluon jet K2, three-particle cut in the CF*T_F*nf channel.
Catani-Grazzini hep-ph/9908523 eqs. (63),(68), h=alpha_s/(4*pi).
"""
from functools import lru_cache
import json
from pathlib import Path
import sympy as s
from endpoints import _read,CF,F
from v20end_barnes import H,e,params,xi,evaluate
ROOT=Path(__file__).resolve().parents[1]

def one_propagator(hi):
    """Fold 2<->3, then 1<->2 inside the single-edge terms with X=s12/s."""
    SS=[]
    PS=[]
    # P_single=(H-2)+(-3-e+Y*(-2+4/H))/X.
    for i,p,v in [(0,0,H-2),(-1,0,-3-e),(-1,1,-2+4/H)]:
        A,B=H,4-4*e+i+p
        C=2-3*e
        SS.append((8*v,[H+i+2*e,H,A,B,C,C],[H,H,2+i,A+B,2*C]))
        a,b,c,d,g=params(2,i,0)
        terms=[(1,i)] if not p else [(1/(g-b),i),(-1/(g-b),i+1)]
        for coeff,L in terms:
            numerator,denominator=xi(2,L,0)
            PS.append((16*v*coeff,[H+2*e,g-c+p]+numerator,[H,2+i,a,d+H]+denominator))
    return evaluate(SS,hi),evaluate(PS,hi)

def two_propagators(hi):
    """Only measurement 23 survives. One massless two-point integral, then Dirichlet."""
    terms=[]
    for f,i,j,k in [(1,0,0,0),(1,2,0,0),(-1/H,1,0,0),(-2/H,0,1,1)]:
        A,B,C=i-2*e,j+2-2*e,k+2-2*e
        terms.append((16*f,[2-H,H-1,H-1,A,B,C],[H,2*H-2,A+B+C]))
    return evaluate(terms,hi)

@lru_cache(None)
def calculate(hi=2):
    a,b=one_propagator(hi)
    c=two_propagators(hi)
    return {'single_12':a,'single_13_23':b,'double_23':c,'K2g_CF_F_three':s.expand(a+b+c)}

if __name__=='__main__':
    out=calculate()
    k=out['K2g_CF_F_three']
    print(k,flush=True)
    rows=json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8'))['K2_three_required']['g']
    for a,t in rows.items():
        diff=s.expand(k.coeff(e,int(a))-_read(t).coeff(CF).coeff(F))
        assert diff==0,(a,diff)
    out['scheme']='h=alpha_s/(4*pi), e=epsilon, CDR. Bare gluon jet g->gqqbar in CF F only.'
    out['checks']='All coefficients from e^-2 through e^1 agree with independent counterterm matching.'
    (ROOT/'results/v20endface_gluon.json').write_text(json.dumps(out,default=str,indent=2)+'\n',encoding='utf-8')
