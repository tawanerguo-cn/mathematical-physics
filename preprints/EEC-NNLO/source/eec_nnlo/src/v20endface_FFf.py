"""Born C_F^2 T_F n_f component of the NNLO EEC forward contact, at mu=Q."""
from functools import lru_cache
import json
import sympy as s
from endpoints import _read,CF,F
from v20endface import read,e,ROOT
from v20endface_contact import matching,endpoints as projected_endpoints

SAVE=ROOT/'results/v20endface_FFf.json'

def assemble():
    cuts={**read('results/v20endface_pp.json'),**read('results/v20endface_psexact.json')}
    main=s.expand(sum(_read(t['value']) for t in cuts.values()))
    secondary=read('results/v20endface_ss.json')
    rr=s.expand(main+_read(secondary['secondary_RR']))
    virt=read('results/v20rvjet_exact_FFf.json')
    rv=sum(e**int(k)*_read(v)for k,v in virt['K3q3_epsilon'].items())
    total=s.expand(rr+rv)
    excl=sum(e**int(k)*_read(v)for k,v in virt['K3q3_excluding_PS_SS_virtual'].items())
    assert s.expand(total-main-excl-_read(secondary['secondary_complete']))==0
    ref=read('results/v20end_match.json')['K3_three_four_required']['q']
    for k in range(-6,1):
        t=_read(ref.get(str(k),'0')).coeff(CF,2).coeff(F)
        assert s.expand(total.coeff(e,k)-t)==0,(k,total.coeff(e,k)-t)
    X=total.coeff(e,1)
    rr0=s.expand(main+excl).coeff(e,1)
    ans=matching('FFf',full_cut=X)
    assert ans==matching('FFf',remainder=rr0)
    assert not any(f.free_symbols for f in ans.values())
    def obj(t):return {str(j):str(s.expand(t).coeff(e,j))for j in range(-4,2)}
    return {'color':'CF^2 TF nf stripped. Born at Q. e=epsilon=-b. X=[e]K3q;3+4 and J3q in h=alpha_s/(4pi). V0 in a=2h.',
            'RR_primary_measurements':{k:obj(_read(v['value'])) for k,v in cuts.items()},
            'RR_primary':obj(main),'RR_secondary':obj(_read(secondary['secondary_RR'])),
            'K3q4_epsilon':obj(rr),'K3q3_epsilon':obj(rv),'K3q34_epsilon':obj(total),
            'checks':'RR+RV through e^0 equals all counterterm predictions. Adding the secondary line once gives the same result with both RV decompositions.',
            'R_FFf':str(rr0),'X':str(X),**{k:str(v)for k,v in ans.items()},
            'decimal':{k:str(v.evalf(33))for k,v in ans.items()}}

@lru_cache(None)
def closed():
    d=read('results/v20endface_FFf.json')
    return {k:_read(d[k])for k in ('X','J3q','V0','W','R_FFf')}

def endpoints(**kwargs):
    return projected_endpoints('FFf',full_cut=closed()['X'],**kwargs)

if __name__=='__main__':
    out=assemble()
    SAVE.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(closed(),flush=True)
