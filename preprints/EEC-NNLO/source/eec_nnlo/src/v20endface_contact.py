"""Only three-loop 1->3 and 1->4 non-singlet cuts remain unknown.
matching(key, remainder=...) uses the remaining part of [epsilon]K3q;3+4.
matching(key, full_cut=...) uses the full [epsilon]K3q;3+4 in that color.
J3q is in h^3, V0 in a^3. The result is symbolic if neither input is given.
"""
from functools import lru_cache
import json
import sympy as s
from endpoints import _read,CF,CA,F
from v20end import BASIS,W,proj,evaluated_remainder,forward,terms
from v20endface import ROOT,e,read,residues,v0,known,tree_e2

SAVE=ROOT/'results/v20endface_contact.json'
R={k:s.Symbol('R_'+k) for k in W}

@lru_cache(None)
def table():
    return read('results/v20endface_contact.json')['colors']

def matching(key,*,remainder=None,full_cut=None):
    """All values are stripped of their color monomial. Use at most one input convention."""
    if key=='ff':key='Fff'
    src=table()[key]
    out={k:_read(src[k]) for k in ('J3q','V0','W','K3_three_four_e1')}
    if remainder is None and full_cut is None:return out
    if remainder is not None and full_cut is not None:raise ValueError('Choose one input convention')
    if key not in R:raise ValueError('This color is already fixed')
    if full_cut is not None:remainder=s.sympify(full_cut)-_read(src['K3_e1_evaluated'])
    return {k:s.expand(v.subs(R[key],s.sympify(remainder))) for k,v in out.items()}

def endpoints(key,*,remainder=None,full_cut=None,**opts):
    """v20end.terms with all K2 terms absorbed. Supports its scale and denominator options."""
    if key=='ff':key='Fff'
    wr=matching(key,remainder=remainder,full_cut=full_cut)['W']
    return terms(key,remainder=wr if key in R else None,**opts)

def serialize():
    src=read('results/v20end_match.json')
    ref=read('results/v20end_barnes.json')
    k2q,k2g=tree_e2()
    k2q_done=CF*F*_read(ref['2']['K']).coeff(e,2)
    sec=read('results/v20endface_ss.json')
    k3_done=s.expand(CF*F**2*_read(ref['3']['K'])+CF**2*F*_read(sec['secondary_complete']))
    remain=sum(BASIS[k]*t for k,t in R.items())
    k3_e1=s.expand(remain+k3_done.coeff(e,1))
    weight=25*CF/4-11*CA+4*F
    w=s.expand(remain+CF**2*F*_read(sec['SS_real']).coeff(e,1)+weight*(k2q-k2q_done)-7*CF*k2g/4)
    U=s.expand(k3_e1+weight*k2q-7*CF*k2g/4)
    assert s.expand(U-w-evaluated_remainder())==0
    J=s.expand(_read(src['J3_known_local']['q']['0'])-U/3)
    prior=forward()
    result={'scheme':'Born at mu=Q, a=alpha_s/(2*pi), h=a/2, e=epsilon=-b, F=T_F*n_f. V0 in a^3, J3q(0) in h^3.',
            'definition':'X=[e]K3q;3+4. R=X-K3_e1_evaluated. All terms except R are evaluated. W is the previous v20end remainder in terms of R.',
            'known_3body_4body':'Fff complete. FFf includes secondary-line PS and SS (real and virtual). S has no collinear jet.',
            'formula':'V0=V0_intercept-R/48, J3q=J3q_intercept-R/3, W=W_intercept+R. For full X use V0=V0_before_X-X/48.',
            'colors':{}}
    for key,m in BASIS.items():
        r=R.get(key,s.S.Zero)
        wc=proj(w,key)
        jc=proj(J,key)
        x=proj(k3_e1,key)
        a=residues(key)
        b=residues(key,without_vv=True)
        assert s.expand(b[3][1]+x/16)==0
        assert not a[2][1].free_symbols and not b[2][1].free_symbols
        v=v0(key,a[2][1],a[3][1])
        assert s.expand(v-v0(key,b[2][1],b[3][1],without_vv=True))==0
        assert s.expand(v-proj(prior,key).subs(W.get(key,s.Symbol('unused')),wc))==0
        intercept=s.expand(known(key,without_vv=True)+b[2][1]/2)
        assert s.expand(v-intercept+x/48)==0
        d={'color':m,'J3q':jc,'V0':v,'W':wc,'K3_three_four_e1':x,
           'K3_e1_evaluated':s.expand(x-r),'W_intercept':s.expand(wc-r),
           'J3q_intercept':s.expand(jc+r/3),'V0_intercept':s.expand(v+r/48),
           'V0_before_X':intercept,'J3q_before_X':s.expand(jc+x/3)}
        assert all(not u.free_symbols for k,u in d.items() if k not in ('color','J3q','V0','W','K3_three_four_e1'))
        tol={}
        for power,val in src['K3_three_four_required']['q'].items():
            residual=s.expand(_read(val)-k3_done.coeff(e,int(power)))
            tol[power]=str(proj(residual,key))
        if key not in R:assert all(_read(v)==0 for v in tol.values())
        result['colors'][key]={**{k:str(u) for k,u in d.items()},'remaining_K3_Laurent_targets':tol}
    return result

if __name__=='__main__':
    d=serialize()
    SAVE.write_text(json.dumps(d,indent=2)+'\n',encoding='utf-8')
    for k in BASIS:print(k,matching(k)['V0'])
