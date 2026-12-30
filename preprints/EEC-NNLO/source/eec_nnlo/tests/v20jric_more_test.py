"""Coverage for the 33 generated i1 descendants with a separate five-line remainder."""
import json
import sympy as s
from v20jric import results,primitive,families
def load(name):return json.loads((results/('v20jric_'+name+'.json')).read_text(encoding='utf8'))
def test():
    rows=load('more');other=load('answer')
    terms=rows['terms']
    keys={(a['color'],tuple(a['E']))for a in terms}
    orig={(a['color'],tuple(a['E']))for a in other['terms']}
    assert len(keys)==len(terms)==rows['expected']==33
    assert not orig&keys and orig|keys==set(families())
    totals={c:[s.S.Zero]*8 for c in ('FFF','FFA','FAA')}
    for v in terms:
        c,E=v['color'],tuple(v['E'])
        ref=[len(primitive(c,E,j)[1])for j in range(3)]
        assert any(ref)and ref==v['unreduced_counts']
        q=v['A3_RV_b']
        assert q==load(c+'_'+'_'.join(map(str,E))+'_cut1')
        for i in range(8):
            t=s.sympify(q[str(i-6)])
            assert not t.free_symbols
            totals[c][i]+=t
    for c,X in totals.items():
        for i,t in enumerate(X):assert s.expand(t-s.sympify(rows['A3_RV_b'][c][str(i-6)]))==0
    chk=load('chartcheck')
    assert len(chk)==66
    for b in ('2/3','4/3'):
        assert {(t['color'],tuple(t['E']))for t in chk if t['b']==b}==keys
    print('OK: 33 remaining i1 rows, no overlap, 66 reflected rational comparisons, all 48 descendant keys accounted for.')
if __name__=='__main__':test()
