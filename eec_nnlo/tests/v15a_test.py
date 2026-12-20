from v15a import *
def test_v15a():
    assert algebra()
    data=json.loads((ROOT/'results/v15a.json').read_text())
    assert data['density_check']<1e-9 and data['change']<1e-10 and data['LO_test']<1e-10
    h=data['high']
    new=integrate(10,2,36)
    assert np.max(abs(np.array(new['DA'])-h['DA'])/(1+np.abs(h['DA'])))<1e-6
    p=json.loads((ROOT/'results/v15a_raw.json').read_text())
    v=np.r_[np.array(h['AB'])[:,0],h['Cpar_su3']]
    assert np.max(abs(v-p['mean'])/p['se'])<3
    r=json.loads((ROOT/'results/v15a_match.json').read_text())
    for d in r:
        if d['exponent']==9:assert max(d['full']+d['removed_plus_pred'])<6e-7
    # Test the analytic derivative against the primitive weights at X_max.
    for q in [-3.1,.43,2.5]:
        s=.7;t=expit(q);p=t*(1-t)
        v,a=rule(60)
        x=2/(1+np.hypot(1,4*p*np.sinh(s/2)))
        X=x+(1-x)*v
        D=2*(1-X)/X+X*(1+.5*p-X*(t*t+p*(1-t)/2))
        A=2*(1-X)/X+X*(1-2*p)
        assert max(abs((1-x)*np.array([D,A])@a-tail(q,s)))<1e-14
if __name__=='__main__':
    test_v15a()
    print('A5 B5 wide-angle logarithm, raw callbacks and single-soft complement passed')
