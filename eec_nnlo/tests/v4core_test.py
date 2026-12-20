"""Smoke test of the common geometry, pole mask, projection and cut ledger."""
from v4analytic import *
from v4toric import tree,sectors,fan,transform
from v4global import angles
from v4series import summed
from v4assemble import weights
from v4continue import bubble
from v4recover import mk,value
from v4jet_closed import coefficients
from v4audit import repeat
import os
def run():
    mp.dps=50
    cert=load('v4certificate.json')
    assert len(cert['rows'])==411 and sum(v[1] for v in cert['rows'].values())==376606
    assert sum(1 for q in angles(5))==4464
    assert sum(1 for q in angles(4))==16
    assert repeat()
    assert len(load('v4audit.json')['all_sources'])==8
    polar=load('v4poles.json')
    for g,p,m in [('RR',2,8),('RV',4,9),('UV',2,5)]:
        a=polar[g]['bound']
        assert max(map(F,a))==p and a['1']==m
        prec.prec=768;prec.cap=m+3
        from v4continue import unmask,disk
        e=A([0,1]);t=mask(g,disk(1-e))
        for j in range(m):assert 0 in t[j]
        for j in range(3):assert t[m+j].overlaps(unmask(g,e)[j])
        assert abs(t[m]).lower()>0
    test=load('v4series_n3.json')
    assert max(abs(mp.mpf(x)-mp.mpf(test['orders']['128'][j])) for j,x in test['reference'].items())<mp.mpf('2e-21')
    v=load('v4continue.json')['values']['1280']
    assert float(v['err1'].split()[0][1:])<1e-60
    assert F(-1,72) in bubble(1-A([0,1]))[0]
    assert F(-17,108) in bubble(1-A([0,1]))[1]
    for key in 'qgs':
        d=load('v4interp_'+key+'2.json')
        assert len(d['holdouts'])==3
        assert hashlib.sha256((ROOT/'results'/d['file']).read_bytes()).hexdigest()==d['sha']
        assert all(max([len(p)-1 for _,_,_,p in rows])<=d['degree_bound'] for rows in d['rows'].values())
        assert all(p['euler_delta']<1e-32 for t in load('v4phasecheck_'+key+'.json')['rows'] for p in t['points'])
    a=load('v4comparison.json')
    assert sum(len(v['common']) for tab in a.values() for v in tab)==36
    inv=load('v4inventory.json')
    assert sum(v['terms'] for k in ('RVq','RVg','RVs') for v in inv[k].values())==1587772
    t=load('v4jet_closed.json')
    for c,u in coefficients('.5').items():
        assert max(abs(a-mp.mpf(b)) for a,b in zip(u,t['points']['0.5'][c]['laurent']))<mp.mpf('1.e-42')
    u=load('v4ledger.json')
    assert len(u['points'])==9
    for z,r in u['points'].items():
        assert abs(float(r['only_complete_here']['delta']))<6.e-9
    assert abs(weights(3,[2,-1,-1,2,-1])['S']-mp.mpf(40)/99)<mp.mpf('1e-45')
    assert len(load('v4analytic_start.json')['groups']['RV'])==7
    print('v4 unified geometry, Laurent mask, all kernels and cuts: ok')
if __name__=='__main__':run()

def direct_test():
    import v4direct as d
    prec.prec=256;prec.cap=12
    assert d.legtest()==95
    assert d.stress(16)[1]<arb('5e-18')
    # Non-symmetric event and monomial catch accidental use of dict ordering.
    S={(0,1):arb(.125),(1,2):arb(.125),(0,3):arb(.25),(0,2):arb(.25),(1,3):arb(.125),(2,3):arb(.125)}
    rows=[['test',[],[],[([0,1,0,0,0,0],[],0,1,1)]]]
    assert d.tensor(rows,(),[],S)['test'][0].contains(arb('.25'))
    # Same Feynman integral represented with a reversed alpha path.
    U=[arb('0.2'),arb('0.3'),arb('0.5')]
    four=[([0]*6,[0]*5,0,1,1)]
    m=d.tensor([['test',[],[0,3,7],four]],(1,2),U,S)['test']
    f=U[2]*U[1]*S[0,1]+U[2]*U[0]*sum(S[e] for e in [(0,1),(0,2),(1,2)])
    e=A([0,1]);u=e*d.power(f,-1-e)
    assert all(m[i].overlaps(u[i]) for i in range(11))
    # A genuine three-dimensional Smolyak sum, one double pole and a
    # second-order Taylor subtraction. eps^2 times the exact Mellin transform.
    a=(-2,0,1);b=(-3,-1,0)
    got=sum(w*x[0]**2*(1+x[1])*x[2]**3 for x,w in d.sparse(a,b,5))
    ref=(-1+e/(1-e))/(-3*4)
    assert all(got[i].overlaps(ref[i]) for i in range(11))
    assert sum(sum(r.values()) for r in load('v4directcheck.json')['exact_matches'].values())==2592
    assert len(load('v4directnode.json')['table'])==12
    assert max(max(a['128']) for a in load('v4directbench.json')['flow'].values())<1.e-19
    print('Mellin weights, sparse product, reverse routing and actual moment: ok')
if __name__=='__main__':direct_test()
if __name__=='__main__':
    import v4direct as fd
    tables=fd.use_faces()
    for g,n,m in [('RR',281138,6),('RV',95008,7),('UV',460,2)]:
        u=tables[g]['angle']
        assert sum(u.values())==n and max(map(int,u))==m
        r=load('v4smallmask.json')[g]['bound']
        assert max(map(F,r))==2 and r['1']==m
    fd.use_faces(False)
    print('Trace support, detector suppression and refined masks: ok')
if __name__=='__main__':
    meet=load('v4meet.json')['counts']
    assert meet['RV']['7']==[1226,0] and meet['RV']['6'][1]==110
    assert meet['RR']['5']==[480,312]
