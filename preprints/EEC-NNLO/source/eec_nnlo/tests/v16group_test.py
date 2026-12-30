"""Verify quotient, embedding lower bound and a transverse five-leg event."""
from v16group_phys import *
from v16group_cover import witness,select
tab={(c,k,e):p for c,k,e,p in blocks(False)}
v=json.loads((root/'results/v16group_check.json').read_text())
u=np.array(v['samples'])
assert len(tab)==3890
assert np.array_equal(mod_eval(blocks(False),u),np.array(v['symmetrized']))
for c,k,e in tab:
    p=tab[c,k,e]
    assert p.total_degree()==len(e)-2
    assert not divide(p,e)[1]
shapes={e for c,k,e in tab}
w=witness(shapes)
v=json.loads((root/'results/v16group_cover.json').read_text())
assert json.loads(json.dumps(w))==v['witness']
assert sorted(select(shapes))==list(map(tuple,v['parents']))
s={canonical(den(e,f),True)[0]for e in select(shapes)for f,g in maps5}
assert len(s)==265 and s==set(map(tuple,v['measured_shapes']))
assert s<={tuple(x['masks'])for x in json.loads((root/'results/v16all.json').read_text())}
r=json.loads((root/'results/v16group_phys.json').read_text())['rows'][0]
z=compressed(np.array(r['p']),{(c,e):list(p.terms())for (c,k,e),p in tab.items() if k==0})
ref=np.array(r['transverse'])
assert max(abs(z-ref)/(1+abs(ref)))<5e-10
print('RR full-color finite field, denominator reduction, 34-parent cover and stored transverse event passed')
