"""Fast regression for the complete K3q;4 tree subset I=()."""
from v20jetpair_exact import evaluate,planar,s,results,colors
from v20jetpair_check import angular_check
import json
vals,terms,recs,graphs=evaluate()
assert set(vals)=={0,1,2}
assert [sum(n for (D,m),n in graphs.items()if m==i)for i in (0,3,4)]==[923,175,54]
data=json.loads((results/'v20jetpair.json').read_text(encoding='utf8'))
assert planar(vals)==data['planar']
assert data['powers']==list(range(-5,2))
for c,v in vals.items():
    assert all(s.expand(i-s.sympify(j))==0 for i,j in zip(v,data['values'][colors[c]]))
    assert not any(v[:2])
assert s.expand(vals[0][2]+2*vals[1][2]+4*vals[2][2]-16)==0
check=json.loads((results/'v20jetpair_check.json').read_text(encoding='utf8'))
assert len(check['energies'])==40
assert max(r['rel_20'] for r in check['energies'])<1.e-11
assert check['circles'][-1]['scaled']<1.e-29
assert max(q['max_rel'] for q in angular_check())<1.e-11
print('K3q;4 I-empty checked, 25 groups and b^-5 to b^1.')

