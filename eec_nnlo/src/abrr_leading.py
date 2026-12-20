"""Open-interval triple pole from the primary and secondary real-emission regions."""
from abrr_tree import ROOT
from lo import stripped,pair_raw
import mpmath as mp
import sympy as sp
import json

def derive():
    e,t=sp.symbols('epsilon t')
    # Ordered variables in r=s/E² and c=(1-cos theta)/2, modelling c+r in the leading residue.
    assert sp.cancel((1+t)/(1+t))==1
    assert sp.simplify((t**(-1-e)+t**(-e))/(1+t)-t**(-1-e))==0
    light=(-1/(2*e))*(-1/e)
    heavy=(-1/(4*e))*(-1/(2*e))*(-1/e)
    hardK=2*sp.Rational(2,3)*(-1/e**3)
    softK=2*sp.Rational(2,3)*heavy/light/e**2
    secondary=2*sp.Rational(2,3)*(-1/(2*e**3))
    assert sp.cancel(softK+hardK+secondary+7/(3*e**3))==0
    return [sp.cancel(q*e**3) for q in [hardK,softK,secondary]]

def table():
    a,b,c=derive()
    out={'order':'a^3 CF^2 TF nf epsilon^{-3}',
         'detector_order':['PP','PG','SS','PS','GS'],'hardK_soft5':str(a),'softK_hard5':str(b),'secondary':str(c),'points':{}}
    with mp.workdps(52):
        A,B,C=map(lambda x:mp.mpf(int(x.p))/int(x.q),(a,b,c))
        for z in (ROOT/'data/nine_z.txt').read_text().split():
            x=pair_raw(z,True);y=2*pair_raw(z,False)
            p=[(A+B)*x,B*y,0,A*y,0]
            s=[C*x,0,0,C*y,0]
            assert abs(sum(p)+sum(s)+7*stripped(z)/3)<mp.mpf('1e-42')
            show=lambda v:[mp.nstr(q,30) for q in v]
            out['points'][z]=dict(primary=show(p),secondary=show(s),total=mp.nstr(sum(p)+sum(s),30))
    return out
if __name__=='__main__':
    d=table()
    print(d['points']['0.5'])
    (ROOT/'results/abrr_leading.json').write_text(json.dumps(d,indent=2)+'\n')
