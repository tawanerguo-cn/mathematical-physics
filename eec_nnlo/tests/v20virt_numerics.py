"""Lightweight checks of archived finite-H4 integrations and of the two face implementations."""
import json,sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'src'))
from v20virt_full import full_box,box
from v20virt_fsummary import combine

def load(file):return json.loads((root/'results'/file).read_text(encoding='utf8'))
def diff(x,y,tol=1.e-9):
    np.testing.assert_allclose(x,y,atol=tol,rtol=1.e-12)
def test_azimuth():
    a=load('v20virt_az.json')
    from v20virt_bound import solve
    bound=solve()
    assert bound==load('v20virt_bound.json') and bound['max_orders']==[10,3,5]
    assert len(a['hard'])==3 and max(r['max_scaled']for r in a['hard'])<1.e-27
    assert len(a['circles'])==6 and {(str(r['chart']),str(r['cut']))for r in a['circles']}=={(ch,c)for ch in ('12','13','14')for c in ('0','1/100')}
    for row in a['circles']:
        assert row['N']>=160 and len(row['values'])==6 and row['scaled']<1.e-41
def test_face():
    X,Y,r,A=np.meshgrid([.021,.64],[.007,.41],[.003,.57],[.05,1.2,2.7],indexing='ij')
    for part in range(6):
        for z in (.25,.5,.75):
            S,W,C=full_box(z,part,X,Y,r,A)
            s,w,c=box(z,part,X,Y,r,A)
            diff(S,s);diff(W,w)
            diff(C[...,3:],c,1.e-6)
def test_precision():
    data=load('v20virt_faf.json')
    assert data==combine()
    assert data['colors']==['FFf','FAf','Fff'] and len(data['runs'])==4
    assert abs(data['calibration']['Fff_delta'])<.01
    assert max(data['precision_test']['sum_abs_weighted_quad_minus_extended'])<2.e-6
    sides=load('v20virt_sides.json')
    assert sides['colors']==data['colors'] and len(sides['summary'])==2
    for z,row in sides['summary'].items():
        g,h=row['runs']
        assert g['n']==10 and h['n']==14 and g['z']==h['z']==float(z)
        for a in (g,h):diff(np.sum(a['cells'],axis=0)-np.sum(a['ct'],axis=0),a['H4'])
        diffs=np.array(h['cells'])-np.array(g['cells'])
        diff(row['H4'],h['H4'])
        diff(row['sum_cell_changes'],abs(diffs).sum(axis=0))
        diff(row['difference'],diffs.sum(axis=0))
        diff(row['Fff_delta'],row['H4'][-1]-row['Fff_reference'])
        assert abs(row['Fff_delta'])<.5
def test_pg():
    for n,m in [(7,4),(9,5)]:
        d=load(f'v20virt_pg_{n}_{m}.json')
        g=load(f'v20virt_pguard_{n}.json')
        diff(np.sum(d['cells'],axis=0)-np.sum(d['ct'],axis=0),d['H4'])
        diff(d['H4'],g['before'])
        diffs=np.array(g['cells'])-np.array(d['cells'])
        for r in g['audit']:
            diff(r['correct'],diffs[r['part']])
            assert np.min(np.array(r['sumabs'])-abs(np.array(r['correct'])))>=-1.e-11
        diff(np.sum(g['cells'],axis=0)-np.sum(g['ct'],axis=0),g['H4'])

def test_resolved():
    from v20virt_psummary import assemble
    from v20virt_pedge import edge
    from v20vvrest_mom import faces
    from v20virt_full import grids
    d=load('v20virt_psummary.json')
    assert d==assemble([(r['n'],r['m'])for r in d['runs'][3:]])
    for run in d['runs']:
        diff(np.sum(run['cells'],axis=0)-d['ct'],run['H4'])
    for part in range(6):
        for z in (.25,.5,.75):
            powers=(1.25,1.14,1.64)
            args,w=grids(z,part,5,3,powers)
            S,W,C=full_box(z,part,*args)
            v=(w[...,None]*(C-faces(z,part,args))).sum(axis=(0,1,2,3))
            diff(v,edge(z,part,5,3,powers).sum(axis=0),1.e-7)

if __name__=='__main__':
    test_azimuth()
    test_face()
    test_precision()
    test_pg()
    test_resolved()
    print('OK v20virt numerics')
