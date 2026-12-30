"""Round-trip raw RR coverage, aggregate coefficients and direct projected residues."""
from v20ledger import *
import sympy as s

def check():
    idx=read('v20ledger_partition')
    G,P=names()
    assert digest(idx['raw'])==idx['sha256']
    assert len(set.union(*P.values()))==sum(map(len,P.values()))==630
    assert all(set(idx['summary'][k]['indices'])==v for k,v in P.items())
    n=0
    for i,(e,T) in enumerate(getlines('RR')):
        row=idx['rows'][i]
        assert row['index']==i and row['masks']==e and i in P[row['group']]
        assert row['global_range']==[n,n+len(T)]
        n+=len(T)
        last=0
        for c,j,l,r in row['local_runs']:
            assert l==last and l<r
            assert all(colors[k]==c and m==j for k,m,*_ in T[l:r])
            last=r
        assert last==len(T)
        assert len({(c,m)for c,k,m,*_ in T})==row['color_numerator_pairs']
    assert n==1128099 and idx['summary']['covered']['records']==98838
    assert idx['summary']['uncovered']['records']==1029261
    exact=read('v20ledger_exact')
    table=read('v20ledger_answer')
    sources=[read(v)for v in files.values()]
    for source in table['sources'].values():assert digest(source['file'])==source['sha256']
    constraints=read('v20ledger_constraints')
    assert max(map(float,exact['max_scaled_circle_comparison'].values()))<1e-20
    for block in ('angular','C_parameter'):
        for c in exact['b_power']:
            obj=exact[block]
            assert s.cancel(s.sympify(obj['covered'][c])-sum(s.sympify(obj[k][c])for k in parts))==0
            assert s.cancel(s.sympify(obj['all'][c])-s.sympify(obj['uncovered'][c])-s.sympify(obj['covered'][c]))==0
    assert s.simplify(s.sympify(exact['C_parameter']['covered']['FAA'])-13*s.pi**2/32+s.Rational(551,192))==0
    for z,row in table['values'].items():
        assert set(row)==set(colors)|{'SU3_nf5'}
        assert all(D(v)==0 for c in ('Fff','S')for v in row[c])
        for c in colors:
            for j,v in enumerate(row[c]):
                ref=sum(D(t['values'][z].get(c,[0]*7)[j+2])for t in sources)
                assert abs(D(v)-ref)/(1+abs(ref))<D('1e-22')
        for v,w in zip(su3(row),row['SU3_nf5']):assert abs(v-D(w))/(1+abs(v))<D('1e-21')
        for c,vals in row.items():
            for a,b,d in zip(constraints['all_rr'][z][c],constraints['uncovered_required'][z][c],vals):
                assert abs(D(a)-D(b)-D(d))/(1+abs(D(a)))<D('1e-20')
    assert max(map(float,read('v20ledger_stability')['max_scaled_by_power'].values()))<3e-13
    if (results/'v20ledger_recheck.json').exists():
        assert float(read('v20ledger_recheck')['max_scaled_vs_archive'])<1e-9
    print('v20ledger: all 630 geometries, 1128099 records, 86-family sums and direct high poles passed')
if __name__=='__main__':
    with localcontext()as dc:
        dc.prec=50
        check()
