"""Read-only tests of the FFf and FAf full-mass jet subtables."""
import json
from v20jetF import results,table,C,R,ctx,val_orth
from v20jetF_cross import relation
from v20jetF_check import check_shared
import sympy as s

def read(name):
    return json.loads((results/('v20jetF'+name+'.json')).read_text(encoding='utf8'))

def run():
    V=read('')
    orth=list(table())
    assert len(orth)==434 and len(list(table(False)))==416
    assert sum(relation().values())==192
    assert read('_path')['boundary_coefficients']==448
    assert read('_path')['beta_coefficients']==28
    assert max(r['scaled']for r in read('_check')['orthogonal'])<1.e-15
    def keyed(name):
        return {(t['n'],tuple(t['J'])if type(t['J'])==list else t['J']):
                [s.sympify(q)for q in t['epsilon']]for t in V[name]}
    a,b,c=map(keyed,['orthogonal','overlap','combined'])
    for k,row in c.items():
        for j,v in enumerate(row):
            assert s.expand(v-a.get(k,[0]*7)[j]-b.get(k,[0]*7)[j])==0
    for j,v in enumerate(c[0,'total']):
        assert s.expand(v-c[1,'all'][j]-c[2,'all'][j])==0
        assert s.expand(sum(row[j] for (n,J),row in c.items() if type(J)==tuple)-v)==0
        assert s.expand(2*s.sympify(read('_cross')['epsilon'][j])+c[1,(7,)][j]+c[1,(13,)][j])==0
    assert c[0,'total'][2]==s.Rational(-68,15)
    assert abs(float(c[0,'total'][-1])+15474.758612455108)<1.e-8
    ctx.prec=192
    T=val_orth(C('.032'),orth,112)
    assert abs(T[1,(7,)].real)>1000
    tests=check_shared()
    assert len(tests)==120
    assert max(v['scaled']for v in tests)<3.e-13
    print('Passed 850 FFf and 192 FAf rows, Gaussian checks, beta controls and coefficient sums.')
if __name__=='__main__':run()
