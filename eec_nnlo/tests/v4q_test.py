"""Fast test of four-quark kernels, IBP reductions and both sets of pole equations.
The generating commands in derivations/v4q.md additionally recompute all tensors.
"""
import sys
import json
from pathlib import Path
from mpmath import mp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v4q_kernel import diagrams
from v4q_check import wardcheck,colorcheck
from v4q_ibp import ROOT,F,Reduction,load,poles
from v4q_poles import expected,check_point
from v4q_finite import saved,decode,Evaluation
from v4q_high import check
def test_v4q():
    mp.dps=47
    txt=lambda name:json.loads((ROOT/'results'/('v4q_'+name+'.json')).read_text())
    a=txt('check')
    assert len(set(g.name for g in diagrams()))==a['diagrams']==27
    assert sum(a['UV'].values())==a['pairs']==174
    assert wardcheck()==a['Ward']
    assert max(colorcheck().values())<1e-11
    assert all(x['n']==318 and not x['error'] for x in a['matrix_spin'].values())
    h=txt('high')
    assert h['union']==sum(row[2] for row in h['shapes'])==2392
    assert check([((0,2,10,14,15),0,(0,1,2))],[5,6],tuple(map(F,h['S'])))==[[5,3,1]]
    tab=load('q_kernel')
    assert a['serialized']==dict(rows=len(tab['rows']),terms=sum(len(t) for _,_,_,t in tab['rows']))
    for c,e,m,t in tab['rows']:
        assert m[0]==0 and all((x&y)==x and x!=y for x,y in zip(m,m[1:]))
        assert all(len(row)==14 and sum(row[3:])==4 and 2*row[9]+sum(row[10:])<=3 for row in t)
    for ch in 'qg':
        for i,(entry,v) in enumerate(zip(saved(ch),txt('finite')[ch],strict=True)):
            assert entry['S']==v['S']
            S=tuple(map(F,entry['S']))
            if ch=='q' and i==1:
                assert json.loads(json.dumps(check_point(ch,S,tab)))==entry
            r=Reduction(S)
            target=expected(ch,r)
            ev=Evaluation(r)
            for c,u in entry['basis'].items():
                basis=decode(u)
                assert poles(basis)==target[c]
                assert abs(ev.finite(basis)-mp.mpf(v['finite'][c]))<mp.mpf('1e-29')
            if 'worst' in v:assert v['worst']<1e-32
            if ch=='q':assert v['singlet']['error']<2.e-11
    from v4q_eps import assemble,integrate,objects
    import numpy as np
    high=txt('eps')['points'][1]
    assert len(high['masters'])==66
    assert max(max(v[-1]) for v in high['jacobi']['channels'])<1.e-7
    r,chs=objects(1)
    val={tuple(k):np.array(v) for k,v in high['masters']}
    mass={k:float(v) for k,v in r.mass.items()}
    for length in [4,5,6]:
        k=next(m for m in val if len(m)==length)
        trial=integrate(k,mass,N=15,scale=.39,reverse=True)
        assert np.allclose(trial,val[k],rtol=1.e-8,atol=1.e-9)
    for ch,tab in chs.items():
        for c,terms in tab.items():
            assert np.allclose(assemble(r,terms,val),high['channels'][ch][c]['value'],rtol=1.e-11,atol=1.e-10)
    from flint import arb
    from v4q_bound import certified
    cert=txt('bound')
    assert cert['rho']=='7/11' and cert['N']==100
    k=tuple(cert['key'])
    assert list(val[k])==cert['reference']
    z,bound,ratio=certified(k,r,cert['weights'],N=14)
    assert str(ratio)==cert['rho']
    for j,v in enumerate(val[k]):
        assert abs(z[j]-arb(v))<arb(bound[j])
        assert abs(arb(cert['sums'][j])-arb(v))<arb(cert['bounds'][j])
    print('v4q UV, CDR, color, IBP, q and g pole, finite and higher epsilon point checks passed')
if __name__=='__main__':test_v4q()
