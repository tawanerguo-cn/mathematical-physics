"""Post-computation N=4 SYM check, never an input to a QCD sector.
Kologlu et al. arXiv:1905.01311 Eqs. (7.17), (7.19), (7.94), (7.96).
Korchemsky arXiv:1905.01444 Eq. (4.14) for the regular moments.
"""
import json
from pathlib import Path
import sympy as sy

results=Path(__file__).resolve().parents[1]/'results'
def read(name):return json.loads((results/name).read_text(encoding='utf8'))

def top(f,w):
    t=sy.Symbol('t')
    z={sy.pi:sy.pi*t}
    for k in (3,5,7):z[sy.zeta(k)]=sy.zeta(k)*t**k
    P=sy.Poly(sy.sympify(f).xreplace(z),t)
    assert P.degree()<=w
    return P.nth(w)

def verify(partial=False):
    Q=read('v20end.json')
    names=('FFF','FFA','FAA')
    p,z=sy.pi,sy.zeta(3)
    target={'v0':16*(3*z**2/16-109*p**6/30240),
            'v1':16*(-7*z**2/16-197*p**6/40320),
            'mu0':16*(z**2/4+1027*p**6/120960),
            'mu1':16*(7*z**2/16+197*p**6/40320)}
    assert sy.expand(target['v0']+target['v1']+target['mu0'])==0
    def static(key):return sy.expand(sum(top(Q[c][key],6)for c in names))
    for key in ('v1','mu1'):assert static(key)==sy.expand(target[key])
    V={}
    for c in names[:2]if partial else names:
        J=read('v20jetjoin_'+c+'.json')
        assert J['rg_ok']and J['rows_left']==0
        w=sy.Symbol('W_'+c)
        H={k:sy.sympify(Q[c][k]).subs(w,sy.sympify(J['W']))for k in target}
        assert not sy.expand(H['v0']-sy.sympify(J['V0']))
        V[c]={k:top(v,6)for k,v in H.items()}
    predicted=sy.expand(target['v0']-V['FFF']['v0']-V['FFA']['v0'])
    assert predicted==-5*z**2-44*p**6/945
    print('FAA v0, weight six if equal to SYM',predicted,flush=True)
    if partial:return
    actual={k:sy.expand(sum(v[k]for v in V.values()))for k in target}
    delta={k:sy.expand(actual[k]-target[k])for k in target}
    out=dict(scope='Comparison after summing FFF, FFA, FAA with CF=CA. No fitting or reconstruction.',
             scale='2*(2**3) after stripping CA^3, comparing weight six only',
             source=['https://arxiv.org/pdf/1905.01311#page=78','https://arxiv.org/pdf/1905.01444#page=24'],
             QCD=V,QCD_sum=actual,SYM_scaled=target,difference=delta)
    print('checks',delta)
    (results/'v20endFAweight.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    return delta
if __name__=='__main__':
    import sys
    verify('--partial'in sys.argv)
