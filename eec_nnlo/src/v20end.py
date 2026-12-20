"""Color-resolved EEC endpoint distribution for a=alpha_s/(2*pi).

Unknown forward matching after direct integration is represented by W_FFF,...
The bulk R(z) is not part of this module. For a polynomial test phi, its
ordinary moments can be passed to action(); mu0,mu1 follow from conservation.
"""
from functools import lru_cache
from pathlib import Path
from math import comb,factorial
import json
import sympy as s
import endpoints as ep
from endpoints import _read,CF,CA,F,S

ROOT=Path(__file__).resolve().parents[1]
BASIS={'FFF':CF**3,'FFA':CF**2*CA,'FAA':CF*CA**2,'FFf':CF**2*F,
       'FAf':CF*CA*F,'Fff':CF*F**2,'S':S}
W={k:s.Symbol('W_'+k) for k in list(BASIS)[:5]}
def proj(x,key):
    return s.Poly(s.expand(x),CF,CA,F,S).coeff_monomial(BASIS[key])

@lru_cache(None)
def evaluated_remainder():
    """Directly calculated part of U in v20end_match, including the secondary line."""
    d=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))
    eps=s.Symbol('e')
    two=_read(d['2']['K']).coeff(eps,2)
    three=_read(d['3']['K']).coeff(eps,1)
    sec=_read(d['FFf']['known_cut']).coeff(eps,1)
    return s.expand(CF*F*((25*CF/4-11*CA+4*F)*two+F*three+CF*sec))

@lru_cache(None)
def forward():
    h=json.loads((ROOT/'results/moments_contacts.json').read_text(encoding='utf-8'))
    local=json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8'))
    part=_read(local['J3_known_local']['q']['0'])
    part=s.expand(part-evaluated_remainder()/3)
    out=0
    for key,m in BASIS.items():
        row=h['ff' if key=='Fff' else key]
        assert _read(row['color'])==m
        # Check SIA + known small-angle mixing, including the conversion from h to a.
        base=s.expand(_read(row['H3_in_h'])/8+_read(row['mixed_in_a']))
        assert s.expand(base-_read(row['known_base']))==0
        v=s.expand(base+proj(part,key)/16-W.get(key,0)/48)
        if key in ('Fff','S'):assert s.expand(v-_read(row['V0']))==0
        out+=m*v
    return s.expand(out)

@lru_cache(None)
def full(scale_log=0,normalized_total=False):
    a=ep.coefficients(3,scale_log=scale_log,normalized_total=normalized_total)
    lr=s.sympify(scale_log)
    b0=(11*CA-4*F)/3
    b1=(34*CA**2-20*CA*F-12*CF*F)/3
    d0,d1,d2,d3=ep.v0(0),ep.v0(1),ep.v0(2),forward()
    if normalized_total:
        r1,r2,r3=[ep.total(n) for n in (1,2,3)]
        d1=s.expand(d1-r1*d0)
        d2=s.expand(d2-r1*d1-r2*d0)
        d3=s.expand(d3-r1*d2-r2*d1-r3*d0)
    a['v0']=s.expand(d3+b0*lr*d2+(b0**2*lr**2+b1*lr)*d1/4)
    a['mu0']=s.expand(a['total']-a['v0']-a['v1'])
    a['mu1']=a.pop('m2')
    return a

def terms(key,*,scale_log=0,normalized_total=False,remainder=None):
    """Return stripped coefficients. remainder is this color's scalar W value."""
    if key=='ff':key='Fff'
    if key not in BASIS:raise KeyError(key)
    d=full(scale_log,normalized_total)
    if remainder is not None and key not in W:raise ValueError('Matching already fixed')
    def get(x):
        y=proj(x,key)
        if remainder is not None:y=y.subs(W[key],s.sympify(remainder))
        return y
    return {k:[get(v) for v in t] if isinstance(t,list) else get(t) for k,t in d.items()}

def plus_moment(n,k,back=False):
    """[ln^k(x)/x]_+ on z^n where x=z or 1-z."""
    if not n:return s.S.Zero
    fac=(-1)**k*factorial(k)
    if not back:return s.Rational(fac,n**(k+1))
    return fac*sum(s.Rational((-1)**j*comb(n,j),j**(k+1)) for j in range(1,n+1))

def action(key,phi,regular=None,**kwargs):
    """Distribution on a polynomial phi (ascending coefficients).
    Supply ordinary moments integral z^n R_n dz for n>=2, or get formal symbols.
    Supplying mu0 overrides its conservation value and needs a consistent W.
    """
    c=terms(key,**kwargs)
    regular=regular or {}
    ans=s.S.Zero
    for n,f in enumerate(phi):
        if f==0:continue
        x=c['v1']+(c['v0'] if n==0 else 0)
        x+=sum(v*plus_moment(n,k,label=='back') for label in ('small','back')
               for k,v in enumerate(c[label]))
        x+=regular.get(n,c['mu'+str(n)] if n<=1 else s.Symbol('mu'+str(n)+'_'+key))
        ans+=x*s.sympify(f)
    return s.expand(ans)

def from_regular_integral(key,mu0,**kwargs):
    """A second way to fix W once the finite ordinary zeroth moment is known."""
    if key not in W:raise ValueError('Unknown channel or matching already fixed')
    c=terms(key,**kwargs)
    return s.expand(48*(s.sympify(mu0)-c['mu0'].subs(W[key],0)))

def pending_cuts():
    """Required Laurent terms after removing the evaluated bare cuts."""
    jet=json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8'))
    bare=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))
    eps=s.Symbol('e')
    known2=CF*F*_read(bare['2']['K'])
    known3=CF*F**2*_read(bare['3']['K'])+CF**2*F*_read(bare['FFf']['known_cut'])
    out={}
    for name,channel,known in [('K2_three_required','q',known2),('K2_three_required','g',0),
                              ('K3_three_four_required','q',known3)]:
        remaining={int(p):s.expand(_read(v)-s.expand(known).coeff(eps,int(p)))
                   for p,v in jet[name][channel].items()}
        assert all(t.coeff(F,2)==0 for t in remaining.values())
        if name.startswith('K2') and channel=='q':
            assert all(t.coeff(F)==0 for t in remaining.values())
        out[name[:2]+'_'+channel]={str(p):str(v) for p,v in remaining.items()}
    return out

def serialize():
    d={'convention':'Born at Q, a=alpha_s/(2*pi), k ascending. delta(z)=v0, delta(1-z)=v1. mu0 and mu1 are regular moments after global plus subtraction.',
       'status':'W is unresolved for FFF, FFA, FAA, FFf, FAf. S uses v19. Fff obtained directly from collinear splitting. No finite-angle spectrum.',
       'W_definition':'W=U-U_evaluated. U definition in v20end_match.json.',
       'U_evaluated':str(evaluated_remainder()),
       'required_laurent_terms_of_unevaluated_cuts':pending_cuts()}
    for k,m in BASIS.items():
        c=terms(k)
        assert s.expand(action(k,[1])-c['total'])==0 and s.expand(action(k,[0,1])-c['total']/2)==0
        d[k]={'color':str(m),'forward_complete':k not in W,
              **{a:list(map(str,v)) if isinstance(v,list) else str(v) for a,v in c.items()}}
    return d
if __name__=='__main__':
    (ROOT/'results/v20end.json').write_text(json.dumps(serialize(),indent=2)+'\n',encoding='utf-8')
    print('forward constants resolved:',[k for k in BASIS if k not in W])
