"""Checks for the direct leading-colour C moment and its retained samples."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_summary import *
def test():
    doc=load('v20cmlc_summary')
    groups=[(w['tag'],w['first'],w['count'])for w in doc['blocks']]
    checks=[(w['tag'],w['first'],w['count'])for w in doc['unreduced_check']]
    assert doc==json.loads(json.dumps(summary(doc['central_grid'],groups,checks)))
    grid=load('v20cmlc_four_'+doc['central_grid'])
    v=4*np.pi**2-33
    for label,k in zip(('minusS','O_minus_D','pairQ','pairG','triQ','triG','minusXY'),(-16,6,7,8,2,3,-10)):
        assert abs(grid[label][0]-k*v)<2e-10,(label,grid[label][0],k*v)
    assert np.max(abs(np.array(grid['poles'])[:,0]))<1e-10
    assert np.max(abs(np.array(grid['poles'])[:,1]))<4e-5
    assert np.max(abs(np.array(grid['sum'])[:3]))<.003
    local=load('v20cmlc_diagnostics')['local']
    assert local['triplets']==75 and local['pair_sum']<1e-13
    assert local['additive_max']<1e-13 and local['slope_max']<1e-7
    soft=load('v20cmlc_soft')
    fine=soft['grids'][-1]
    comp=np.array([fine['cap'],fine['adjacent']])
    assert np.max(abs(comp-np.array(soft['mean'])[:,1:])/np.array(soft['se'])[:,1:])<3.5
    assert np.max(abs(np.array(fine['sum'])-soft['grids'][0]['sum']))<2e-6
    tree=load('v20cmlc_tree')
    assert max(x['absolute']for x in tree['comparison'])<1e-11
    assert max(map(abs,tree['difference']))<2e-6
    r=doc['estimate']
    assert r['total_points']==sum(w['count']*2**w['settings']['n']for w in doc['blocks'])
    assert np.isfinite([r['H5'],r['se']]).all() and r['se']>0
    assert abs(r['poles_and_finite'][3][0])<3*r['poles_and_finite'][3][1]
    check=doc['unreduced_check'][0]['scales']['18']
    assert abs(check[0]-r['H5'])<3*np.hypot(r['se'],check[1])
    print('leading-colour H5 C',r['H5'],'scramble se',r['se'],'samples',r['total_points'])
if __name__=='__main__':test()

