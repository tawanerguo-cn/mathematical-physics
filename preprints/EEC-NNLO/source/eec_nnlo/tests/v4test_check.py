"""Check the saved cut data, recompute one box cut and one integrated box.
With --mutations, replay two historical failures against physical tree products.
"""
from pathlib import Path
import sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v4test_cuts import ROOT,point,sample,digest,table,cut_tab,rhs,basis,validate
from v4test_box_cuts import physical

def report(stem):
    return json.loads((ROOT/'results'/('v4test_'+stem+'.json')).read_text())

def test_report():
    data=report('cuts')
    validate(data)
    assert data['D']==[4,6,8] and data['N']==[2,3,4]
    assert data['seeds']==[21,133]
    assert sum(len(r['tests']) for r in data['kernels'].values())==120
    b=np.array([basis(n) for n in data['N']])
    for ch,r in data['kernels'].items():
        for rec in r['tests']:
            a=np.array(rec['table_labels'])
            v=np.array([b[:,:3]@a[:3],b[:,3:5]@a[3:5],b[:,5]*a[5],[a[6]]*3]).T
            assert np.allclose(v,rec['tree_by_N'],rtol=1e-8,atol=1e-8)
    t=report('box_cuts')
    assert t['sha256_decompressed']==digest('test_box')
    assert t['row_count']==t['covered_rows']==36
    assert len(t['tests'])==30
    for r in t['tests']:
        assert abs(r['table']-r['tree'])<1.e-9*max(1,abs(r['tree']))
    p=point(6,21)
    k,l=sample(p,15,21)
    n=cut_tab(table('test_box'),p,15,k,l)[-1]
    h=(physical(p,15,k,l)+physical(p,15,l,k))/2
    assert abs(n-h)<1.e-9*max(1,abs(h))
    print('CDR RV cuts, 120 open-current/4q and 30 singlet box checks passed')

def test_integrated_box():
    from mpmath import mp
    from v4q_ibp import load,point as ratpoint,POINTS
    from v4test_box import compare
    from v4test_box_poles import run
    assert json.loads(json.dumps(run(save=False)))==report('box_poles')
    t=report('box')
    assert t['sha256_decompressed']==digest('test_box')
    assert t['simplex_vs_IBP']['ranks']==[[4,1,24],[4,2,66],[4,3,143],[4,4,186]]
    assert len(t['points'])==3
    with mp.workdps(70):
        assert all(not p['poles'] and p['error']<1.e-50 for p in t['points'])
        got=compare(load('test_box_kernel'),ratpoint(POINTS[1]),False)
        assert got['error']<1.e-50
        assert json.loads(json.dumps(got['basis']))==t['points'][1]['basis']

def mutations():
    """Restore the wrong coefficients only in RAM. A failed negative control is fatal."""
    p=point(4,21)
    k,l=sample(p,5,21)
    r=cut_tab(table('q'),p,5,k,l)
    # All direct terms on this cut have the parallel contraction.
    a=basis(3)[3:5]@r[3:5]
    b=list(rhs('q',p,5,k,l))[1][1]
    print('parallel N=3, mutated/correct/tree',a/2,a,b)
    assert abs(a-b)<1.e-8 and abs(a/2-b)>1.
    k,l=sample(p,12,21)
    rows=[v for v in table('g') if v[0]==4]
    tri=cut_tab([v for v in rows if len(v[2])==3],p,12,k,l)[4]
    bubble=cut_tab([v for v in rows if len(v[2])==2],p,12,k,l)[4]
    t=list(rhs('g',p,12,k,l))[1][1]/basis(3)[4]
    print('FAf, mutated/correct/tree',bubble-tri,bubble+tri,t)
    assert abs(bubble+tri-t)<1.e-8 and abs(bubble-tri-t)>20.

if __name__=='__main__':
    test_report()
    test_integrated_box()
    if '--mutations' in sys.argv:mutations()
