"""Check independently that the exchange normal shift enters FFA once."""
from v20mix import read,stored,np
def check():
    rep=read('v20mixnine_corrected')
    ref=read('v20cmex_nine')
    order=rep['side_covariance_H5']['order']
    old=read('v20mixnine')
    for k,p in rep['points'].items():
        z=float(k)
        e=ref['points'][k]
        q=old['points'][k]
        assert p['H5_3g']==q['H5_3g'] and p['H3']==q['H3'] and p['H4']==q['H4']
        assert abs(stored(z)-stored(z,legacy=True)-e['shift'][1])<2e-9
        assert p['H5_exchange']==e['total'][1]
        assert abs(p['H5']-p['H5_3g']-p['H5_exchange'])<2e-9
        assert abs(p['H5_np5b']['difference']-p['H5']+p['H5_np5b']['value'])<2e-9
        assert p['scramble_se']['exchange']==e['stderr'][1]
    ids=[3*ref['angles'].index(z)+1 for z in order]
    delta=np.array(ref['shift_covariance'])[np.ix_(ids,ids)]
    x=np.array(old['side_covariance_H5']['matrix'])+delta
    y=np.array(rep['side_covariance_H5']['matrix'])
    np.testing.assert_allclose(x,y,rtol=2e-12,atol=5e-8)
    assert np.linalg.eigvalsh(y).min()>-1e-8
    print(len(rep['points']),'points verified. Max abs covariance discrepancy',np.max(abs(x-y)))
if __name__=='__main__':check()
