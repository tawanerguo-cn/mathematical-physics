"""Accept detector 02 only from the direct transverse Gaussian expressions.
The earlier v angular projection is preserved as a diagnostic and excluded."""
import json
import sympy as s
from v20input import results
def load(name):return json.loads((results/('v20jric_'+name+'.json')).read_text(encoding='utf8'))
def save(name,obj):
    (results/('v20jric_'+name+'.json')).write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
def run():
    dx={q:load('dx_'+q)for q in '0vrz'}
    alt=load('dxrev_v');reference=load('last_det1_parts')
    assert all(not s.expand(s.sympify(x)-s.sympify(alt[k]))for k,x in dx['v'].items())
    diffs={}
    for q,basis in [('0',['01','02']),('r',['r1']),('v',['v1']),('z',['z2'])]:
        diffs[q]=[s.expand(s.sympify(dx[q][str(k-6)])-sum(s.sympify(reference[h][k])for h in basis))for k in range(8)]
        assert any(diffs[q])==(q=='v')
    diag=dict(scope='Audit only. The angular v term is excluded from the accepted answer. Direct orders XY and YX agree.',delta_direct_minus_angular=diffs)
    save('dx_cross',diag)
    D={k:s.expand(sum(s.sympify(t[str(k)])for t in dx.values()))for k in range(-6,2)}
    assert not any(v.free_symbols for v in D.values())
    save('last_det1',D)
    N=[str(s.N(x,42))for x in D.values()]
    save('last_det1_numeric',dict(scope='Additional FAA detector 02. Direct transverse Gaussian. No factor 16.',powers=list(D),numbers=N))
    print(D,flush=True)
if __name__=='__main__':run()
