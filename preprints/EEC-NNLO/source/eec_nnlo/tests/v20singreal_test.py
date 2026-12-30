"""Smoke tests for the elementary sphere, exact jets and deterministic R_P."""
from v20singreal import guard,ROOT,project
from v20singreal_sum import chart,paired,complete,tensor_blocks
from v20singreal_gen import compile_graphs
from v20singreal_jet import jets
from v20singreal_check import independent
from flint import fmpq as Q,arb
import numpy as np
import json
def load(name):
    return json.loads((ROOT/f'results/v20singreal_{name}.json').read_text(encoding='utf8'))
def test_degrees():
    for j,info in enumerate([(8,2),(14,1),(6,2)]):
        g=compile_graphs(j)
        assert (len(g['names']),g['poly'])==info
        assert len(g['rows'])==(52 if j==2 else 68)
        assert max(g['degrees'])==info[1]+1
def test_exact():
    exact=load('exact')
    from v20singreal_exact import Full,kinematics
    p=kinematics(*(Q(exact[i])for i in ['z','b','kx','ky','L','r']))
    y=project(.5,[[49/289,.6,.4,2/3,2/3,1/3]],prec=2,tol=0)[0]
    for i,k in enumerate(['same','cross','qg']):
        f=Full(p,i);f.reduce()
        assert str(f.constant)==exact[k]['constant']
        assert f.scalar().overlaps(arb(exact[k]['result']))
        assert abs(float(f.scalar())/((13/17)*.6**2)-y[i])<1.e-13
    assert max(abs(y[3:6]))<1.e-28
def test_direct():
    for j in load('check'):
        val=project(j['z'],[j['point']],prec=2,tol=0)[0,:3]
        assert max(abs(val-j['analytic']))<1.e-13
        assert max(abs(val-j['direct'][-1]['values']))<3.e-11
    a=load('check')[0]
    assert max(abs(independent(a['z'],a['point'],16)-a['analytic']))<3.e-11
def test_orbit():
    a=load('arc')
    ans=jets(.5,[[a['P'],a['L'],float(arb(a['w'])),a['y'],.3,.025]])[0,:,:10]
    reference=np.array([[float(arb(x))for x in z['coefficients']]for z in a['terms']])
    print('max jet disagreement',np.max(abs(ans-reference)))
    assert np.max(abs(ans-reference))<5.e-12
    assert all(q['adaptive']['error']<1.e-11 for q in load('jet'))
def test_chart():
    x,w=next(tensor_blocks((2,2,2,4,5)))
    p,j=chart(.5,x);z=p[:,0]/(1+p[:,0])
    k=p[:,3:];a=k[:,2];b=k[:,0]*2*np.sqrt(z*(1-z))+a*(1-2*z)
    h=np.sqrt(1-(1-z)*np.cos(np.pi*x[:,3])**2)
    assert np.max(abs((1-a)/(1-b)-(h+np.sqrt(z)*np.cos(np.pi*x[:,3]))/(h-np.sqrt(z)*np.cos(np.pi*x[:,3]))))<1.e-10
    assert np.max(abs((k*k).sum(axis=1)-1))<3.e-15
    u,h=paired(.5,x)
    assert np.max(abs(u[:len(x),3:]+u[len(x):,3:]))<1.e-15
    combined=complete('1/2',level=1)
    q=combined['RR_projection']
    assert abs(combined['nonreal']+q['total']-combined['total'])<1.e-14
    assert abs(q['total']-load('05')[0]['total'])<3.e-12
    assert q['clipped']==0
def test_summary():
    rows=load('summary')['S']
    assert [x['z']for x in rows]==[.01,.05,.1,.25,.37,.5,.75,.9,.95,.99]
    for r in rows:
        assert abs(r['total']-(r['nonreal']+r['RR']))<1.e-14
        assert r['RR']==r['levels'][-1]['total']
        assert all(v['clipped']==0 for v in r['levels'])
        assert all(max(v['weighted_residual'])<2.e-8 for v in r['levels'])
        assert ('edge'in r['levels'][0])==(r['z']>=.95)
if __name__=='__main__':
    guard()
    for test in [test_degrees,test_exact,test_direct,test_orbit,test_chart,test_summary]:
        test();print('pass',test.__name__,flush=True)
