"""Fast checks for the regulated identical-exchange CDR polynomials."""
from cdri5 import *
from cdri5_check import current,expand,rational
from idt5 import event
from idt5_cdr import rank5
from pathlib import Path
import numpy as np
import json

def run():
    read=lambda k:json.loads((ROOT/'results'/('cdri5_'+k+'.json')).read_text())
    rows=eps_coeffs()
    tab=read('j1')
    assert len(rows)==len(tab['terms'])==5
    assert len(data())==655
    for k,row in enumerate(rows):
        assert len(row)==3
        for j,x in enumerate(row):
            assert all(sum(m)==4 for m in x.monoms())
            assert x==ctx(5).from_dict({tuple(t[:10]):F(t[10],t[11]) for t in tab['terms'][k][j]})
            for o in ORIENT:assert relabel(x,o)==x
        assert row[0]+2*row[1]+4*row[2]==ZERO
    for d in [4,5,F(39,10)]:
        assert expand(rows,d)==poly(d)
    assert [len(x) for x in poly(4)]==[150,272,272]
    try:poly(4,0)
    except ValueError:pass
    else:raise AssertionError('J=0 must fail')
    for d,p in [(4,event(np.random.default_rng(13))),(6,rank5(17))]:
        assert current(p,d,1)['relative']<1.e-10
    fx=read('check')
    assert len(fx['unregulated'])==18 and len(fx['finite'])==12
    assert max(r['relative'] for r in fx['finite'])<1.e-11
    archive=read('identity')
    assert len(archive)==5 and all(k['zero'] and k['progress'][-1][1:]==[0,0] for k in archive.values())
    # New evaluation of the original, unaveraged rational kernel at a rational point.
    from idt5 import evaluate
    s=[F(i,55) for i in range(1,11)]
    K,JK=rational(s,4)
    archive_values=evaluate(s)
    assert K==archive_values[0] and JK==sum(archive_values[1:])-archive_values[0]
    print('cdri5 passed: 5 exact epsilon rows, fixed Born, charge averaging, CDR currents, rational archive check')
if __name__=='__main__':run()
