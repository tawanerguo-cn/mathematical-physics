"""Authoritative RV join after the crossed-pole correction, all 624 families.

The 552 primary families are joined to 17 FFf, 52 FAf and 3 Fff families.
This is the bare RV cut only.  RR, virtual cuts and UV counterterms are not
part of the join.  Nothing is inferred from a renormalization group target.
"""
from v20rvjet_complete import build, fetch, decimal, results, A3, PRIMARY, P, combinations, add_projection, convert
import json
import sympy as s

groups = {
    'v20jrplain': ['013','03','07','0715'],
    'v20jrrot': ['017','037','01715','03715'],
    'v20jreik': ['01311','0131115','01315','031115','0315','0311'],
    'v20rvjet_box': ['0137'],
    'v20jpent_all48': ['013715'],
}
def evaluate():
    out=build(('v20jpent_all48',))
    assert not out['missing_families']
    assert out['required_count']==out['covered_count']==dict(FFF=134,FFA=209,FAA=209,FFf=17,FAf=52,Fff=3)
    out['scope']=('Current bare K3q3 RV result after correcting the (1-r) power in '
                  'the crossed pentagon integral. Includes FFF, FFA, FAA, FFf, FAf and Fff, '
                  '624 families. Other cuts and UV counterterms are excluded.')
    out['normalization']='b=-epsilon, K3q3_epsilon[j]=16*(-1)^j*A3_RV_b[j]'
    out['X_RV']={c:p[1] for c,p in out['K3q3_epsilon'].items()}
    assert all(convert(out['A3_RV_b'][c])==u for c,u in out['K3q3_epsilon'].items())
    projections=combinations()
    for key in ('FFF_plus_2FFA_plus_4FAA','FFF_minus_2FAA'):
        r=projections[key]
        assert add_projection(out['A3_RV_b'],r['weights'])==r
    out['projections']={key:row for key,row in projections.items() if key.startswith('FFF_')}
    assert all(not U[k]for U in out['K3q3_epsilon'].values()for k in (-6,-5))
    out['K3q3_epsilon_decimal']=decimal(out)
    sums={key:fetch(key)['A3_RV_b']for key in groups}
    masks={q for row in groups.values() for q in row}
    checks={}
    for c in PRIMARY:
        raw=fetch('v20jric_audit4_'+c)
        assert set(raw['by_N'])<=masks
        for key,ns in groups.items():
            direct=16*sum(s.Rational(raw['by_N'].get(t,0))for t in ns)
            classic=16*A3(sums[key][c])[-4]
            assert direct==classic,(c,key,direct,classic)
            checks.setdefault(key,{})[c]=direct
        assert s.Rational(raw['K_b'])==out['K3q3_epsilon'][c][-4]
    numer=fetch('v20rvjet_pall')
    assert set(numer)==masks-{'0311'}
    third={}
    for key,ns in groups.items():
        value=16*A3(sums[key]['FFF'])[-3]
        q=[sum(numer[t]['three'][i]for t in ns if t in numer)for i in (0,1)]
        assert max(abs(u-float(value))for u in q)<2e-11
        third[key]=dict(analytic=value,sector=q)
    extended={}
    for c in PRIMARY:
        tabs=fetch('v20jric_audit4_other_'+c)['comparisons']
        angle=fetch('v20rvjet_angular_audit_'+c)
        extended[c]={}
        for key in groups:
            target=16*A3(sums[key][c])[-3]
            if key=='v20jpent_all48':
                fp=s.Rational(angle['fp'])
                values=[u+v+float(fp)for u,v in zip(angle['frozen']['three'],angle['derivative']['three'])]
            else:
                assert s.sympify(tabs[key]['K3_exact'])==target
                values=tabs[key]['values']
            residual=max(abs(z-float(target))for z in values)
            assert residual<2e-11,(key,c,values,target)
            extended[c][key]=dict(analytic=target,sector=values)
    gaussian=fetch('v20rvjet_gaussian_audit')
    assert not gaussian['unmatched']and gaussian['families_by_color']==out['covered_count']
    out['audit']=dict(K_b_m4_by_group=checks,FFF_K_b_m3_by_group=third,K_b_m3_by_group=extended,
                      exact_gaussian_reconstruction=gaussian)
    return out
if __name__=='__main__':
    out=evaluate()
    for c in PRIMARY:print(c,[-out['K3q3_epsilon'][c][p]if p%2 else out['K3q3_epsilon'][c][p]for p in (-4,-3,-2)])
    previous=results/'v20rvjet_audit.json'
    if previous.exists():
        saved=fetch('v20rvjet_audit')
        for c,series in out['K3q3_epsilon'].items():
            assert series==A3(saved['K3q3_epsilon'][c]),('Published coefficients changed, inspect before replacing',c)
    tmp=previous.with_suffix('.writing')
    tmp.write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf8')
    tmp.replace(previous)

