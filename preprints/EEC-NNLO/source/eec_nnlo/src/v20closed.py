"""Born d/dz at a^3. K,J use h=a/2. The RG predictions are tests only."""
from functools import lru_cache
import json
import sympy as s
from endpoints import _read,CF,CA,F,S
from v20end import ROOT,proj,BASIS,W,terms,action
from v20endface_contact import matching,table
from v20casecheck import require_color
save=ROOT/'results/v20closed.json'
powers=tuple(range(-5,2))
nf5={CF:s.Rational(4,3),CA:3,F:s.Rational(5,2),S:s.Rational(40,99)}
def get(name):
    return json.loads((ROOT/'results'/('v20'+name+'.json')).read_text(encoding='utf8'))
def vector(t,p=powers):
    if type(t)==list:
        assert len(t)==len(p)
        t=dict(zip(map(str,p),t))
    assert all(not _read(w) for k,w in t.items() if int(k) not in powers)
    return {n:_read(t.get(str(n),'0'))for n in powers}
def cuts(c,rv_all):
    """Return K3q4, K3q3 in epsilon after disjoint tree and loop assembly."""
    b2e=lambda j:(-1 if j%2 else 1)
    rv=vector(rv_all['K3q3_epsilon'].get(c,{}))
    a=vector(rv_all['A3_RV_b'].get(c,{}))
    assert all(s.expand(rv[j]-16*b2e(j)*a[j])==0 for j in powers)
    if c in ('S','Fff'):return vector({}),rv,0
    if c=='FFf':
        d=get('jetledger_FFf')
        require_color(d.get('color'),c,'v20jetledger_FFf')
        t=vector(d['K3q4_epsilon'],d['powers'])
        alt=get('endface_FFf')
        assert t==vector(alt['K3q4_epsilon']) and rv==vector(alt['K3q3_epsilon'])
        return t,rv,d['count']
    d=get('jetjoin_'+c)
    require_color(d.get('color'),c,'v20jetjoin_'+c)
    assert d['rg_ok'] and d['rows_left']==0 and d['uncovered']==[]
    assert d['records']==d['count']==sum(v['count']for v in d['parts'].values())
    units=[tuple(map(tuple,u))for v in d['parts'].values()for u in v['units']]
    assert len(units)==len(set(units))
    parts=[vector(v['b'],d['powers'])for v in d['parts'].values()]
    b=vector(d['b'],d['powers'])
    assert all(s.expand(b[j]-sum(v[j]for v in parts))==0 for j in powers)
    t={j:b2e(j)*b[j]for j in powers}
    if c=='FAf':
        ref=get('endface_FAf')
        assert rv==vector(ref['K3q3_epsilon']) and t==vector(ref['K3q4_epsilon'])
    return t,rv,d['count']
def encode(v):
    if type(v) in (tuple,list):return [encode(x)for x in v]
    if type(v)==dict:return {str(k):encode(w)for k,w in v.items()}
    return str(s.expand(v))
def combine(values):
    return s.expand(sum(BASIS[c]*v for c,v in values.items()))
def sum_dist(rows):
    d={}
    for k in rows['FFF']:
        if isinstance(rows['FFF'][k],list):
            d[k]=[combine({c:R[k][i]for c,R in rows.items()}).subs(nf5).expand()
                  for i in range(len(rows['FFF'][k]))]
        else:d[k]=combine({c:R[k]for c,R in rows.items()}).subs(nf5).expand()
    return d
def num(d):
    f=lambda v:str(s.N(v,40))
    return {k:[f(t)for t in v] if isinstance(v,list)else f(v)for k,v in d.items()}
def assemble():
    jet=get('end_match')
    rv_all=get('rvjet_audit')
    assert not rv_all['missing_families']
    assert rv_all['required_count']==rv_all['covered_count']
    assert sum(rv_all['covered_count'].values())==624
    expectation=vector(jet['K3_three_four_required']['q'])
    reference=json.loads((ROOT/'results/moments_contacts.json').read_text(encoding='utf8'))
    out=dict(scheme="d/dz. Born, mu=Q, a=alpha_s/(2*pi), h=a/2. F=TF nf. J,K in h^3. Spectrum in a^3. epsilon=-b.",
             distribution="v0 delta(z)+v1 delta(1-z)+sum small[k] [log^k(z)/z]_+ +sum back[k] [log^k(1-z)/(1-z)]_+ + R(z). mu0,mu1 are the first two ordinary R moments inferred by conservation.",
             nf5_substitution=encode(nf5), powers=powers,colors={})
    dist={};X={};fullJ={}
    for c in BASIS:
        rr,rv,n=cuts(c,rv_all)
        total={j:s.expand(rr[j]+rv[j])for j in powers}
        difference={j:s.expand(total[j]-proj(expectation[j],c))for j in powers if j<=0}
        assert not any(difference.values()),(c,difference)
        X[c]=total[1]
        v=matching(c,full_cut=X[c]) if c in W else matching(c)
        assert s.expand(v['K3_three_four_e1']-X[c])==0
        assert all(not t.free_symbols for t in v.values())
        fullJ[c]=v['J3q']
        base=_read(reference['ff'if c=='Fff'else c]['known_base'])
        assert s.expand(base+fullJ[c]/16-v['V0'])==0
        assert s.expand(v['V0']- _read(table()[c]['V0_before_X'])+X[c]/48)==0
        d=terms(c,remainder=v['W'] if c in W else None)
        assert s.expand(d['v0']-v['V0'])==0
        for q in (0,1):
            assert s.expand(action(c,[0]*q+[1],remainder=v['W'] if c in W else None)-d['total']/(1+q))==0
        dist[c]=d
        o=dict(color=str(BASIS[c]),tree_records=n,loop_families=rv_all['covered_count'].get(c,0),
               K3q4_epsilon=encode(rr),K3q3_epsilon=encode(rv),K3q34_epsilon=encode(total),
               checks_through_finite=encode(difference),X=str(X[c]),J3q=str(fullJ[c]),W=str(v['W']),
               distribution=encode(d),decimal=num(dict(X=X[c],J3q=fullJ[c],**d)))
        out['colors'][c]=o
    assert sum(v['tree_records']for v in out['colors'].values())==162425
    from v20endface import tree_e2
    Kq,Kg=tree_e2()
    U=s.expand(combine(X)+(25*CF/4-11*CA+4*F)*Kq-7*CF*Kg/4)
    assert s.expand(_read(jet['J3_known_local']['q']['0'])-U/3-combine(fullJ))==0
    d5=sum_dist(dist)
    e5=dict(X=combine(X).subs(nf5).expand(),J3q=combine(fullJ).subs(nf5).expand(),
            W=combine({c:_read(v['W'])for c,v in out['colors'].items()}).subs(nf5).expand())
    out['nf5']=dict(**encode(e5),distribution=encode(d5),decimal=num(dict(**d5,**e5)))
    return out
@lru_cache(None)
def archive():
    return json.loads(save.read_text(encoding='utf8'))
def coefficient(key,field='v0'):
    """At Q. 'nf5' uses SU(3), u,d,s,c,b electromagnetic charges."""
    if key=='ff':key='Fff'
    q=archive()['nf5']if key=='nf5'else archive()['colors'][key]
    t=(q if field in ('X','J3q','W')else q['distribution'])[field]
    return list(map(_read,t)) if isinstance(t,list)else _read(t)
def endpoints(key,*,scale_log=0,normalized_total=False):
    """All singular coefficients and the first two moments of R. scale_log = log(mu^2/Q^2)."""
    if key=='ff':key='Fff'
    if key=='nf5':
        return sum_dist({k:endpoints(k,scale_log=scale_log,normalized_total=normalized_total)for k in BASIS})
    return terms(key,scale_log=scale_log,normalized_total=normalized_total,
                 remainder=coefficient(key,'W') if key in W else None)
def polynomial(key,phi,regular=None,*,scale_log=0,normalized_total=False):
    """Polynomial in increasing powers. regular contains any available ordinary R moments."""
    d=endpoints(key,scale_log=scale_log,normalized_total=normalized_total)
    from v20end import plus_moment
    def moment(n):
        v=d['v1']+(d['v0']if n==0 else 0)
        v+=sum(c*plus_moment(n,j,side=='back')for side in ('small','back')for j,c in enumerate(d[side]))
        return v+(regular or {}).get(n,d.get('mu'+str(n),s.Symbol('mu'+str(n)+'_'+key)))
    return s.expand(sum(w*moment(j)for j,w in enumerate(phi)if w))
if __name__=='__main__':
    result=assemble()
    save.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    for c,r in {**result['colors'],'nf5':result['nf5']}.items():
        print(c,*(r['decimal'][k]for k in ['J3q','v0','v1']))
