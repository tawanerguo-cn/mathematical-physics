"""The i1 coefficients are independent descendant rows, not additional parents."""
import json
import sympy as s
from v20jric import low,results,fullterms,primitive
def read(name):return json.loads((results/('v20jric_'+name+'.json')).read_text(encoding='utf8'))
def test():
    d=read('answer');keys=low()
    assert len(keys)==15 and d['complete']
    assert d['powers']==list(range(-6,2))
    rows={(t['color'],tuple(t['E'])):t for t in d['terms']}
    assert len(rows)==len(d['terms'])==15 and set(keys)==set(rows)
    cols={k:[s.S.Zero]*8 for k in ('FFF','FFA','FAA')}
    for (c,E),r in rows.items():
        assert not any(primitive(c,E,i)[1]for i in range(3))
        vals=r['A3_RV_b']
        assert vals==read(c+'_'+'_'.join(map(str,E))+'_cut1')
        for i in range(8):
            v=s.sympify(vals[str(i-6)])
            w=sum(s.sympify(z[i])for z in r['det_b'].values())
            assert not v.free_symbols and s.expand(v-w)==0
            cols[c][i]+=v
    for c,V in cols.items():
        for i,v in enumerate(V):assert s.expand(v-s.sympify(d['A3_RV_b'][c][str(i-6)]))==0
    for j in range(3):
        K=read('K'+str(j))
        ref=json.loads((results/f'v20rvjet_icore_K{j}.json').read_text(encoding='utf8'))
        assert len(K)==7 and len(K[-1])==(648 if j==1 else 324)
        assert K[:6]==ref
    checks=read('check')
    for v in checks.values():
        assert len(v['alpha'])==22 and max(t[0]for t in v['alpha'])<1e-11
        assert len(v['angles'])==106 and max(t[0]for t in v['angles'])<1e-10
    ref=read('reflection')
    assert 0<ref['reflected']<=ref['raw'] and ref['delta']==['0']*8
    print('OK: 15 i1 families, 45 detector projections, 256 local quadrature checks, exchanged orientation')
if __name__=='__main__':test()
