"""Repeat exact integration from beta-reduced forms. Test the global translation layer."""
from v17corner import *
from v17global import bank,moment_plan,plan,subtracted,parents
from v17shift import evaluate
def get(n):return json.load(open(root/f'results/v17{n}.json'))
def run():
    a=solve();q,u=solveq()
    assert not any(u.values())
    a.update({k:-v for k,v in q.items()})
    v=get('audit');pred=get('check')
    assert set(a)=={'FFF','FFA','FAA','FFf','FAf'}
    for c,p in a.items():
        i=pred['colors'].index(c);j=int(c.endswith('f'))
        assert not s.cancel(p-s.sympify(pred['angular'][i][j]))
        assert not s.cancel(p-s.sympify(v['formula'][c]))
    assert max(v['worst'][k]for k in ('scaled_GL112','scaled_v12'))<1e-10
    assert len(v['sample'])==9
    assert v['star']['incident']==[20854,8288]
    stats=get('global')
    for j,B in enumerate([json.load(open(root/'results/v16all.json')),list(bank().values())]):
        assert sum(2**len(plan(d))for d in B)==stats['stats'][j]['shifts']
        assert sum(2**len(moment_plan(d,j))for d in B)==stats['stats'][j]['moment_shifts']
    assert max(max(d['circle'],d['jacobi'])for d in stats['samples'])<1e-10
    assert sum(len(a)for e,n,a,c in get('momentfan'))==66
    assert sum(len(c)for e,n,a,c in get('momentfan'))==150
    assert sum(bool(v)for e,L in get('endpoint')['rows']for w,v in L)==202
    W=get('zeros');assert len(W)==7 and all(all(n==0 for p,n,b in A.values()) and all(b==1 for p,n,b in B.values()) for e,w,(A,B)in W)
    test=evaluate(.5,.55,.81,34)
    assert np.max(abs(test-np.array(get('shift')['0.5'][0]['value'])))<1.e-8
    print('v17 exact RR leading poles, quotient integrals, global projections and endpoint directions passed')
if __name__=='__main__':run()
