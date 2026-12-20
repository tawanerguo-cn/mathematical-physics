from v12ang import *
def check():
    with mp.workdps(50):
        f=geomfactor
        j=2-3*mp.log(mp.mpf(3)/16)
        assert mp.almosteq(f(0),1)
        assert mp.almosteq(mp.diff(f,0),j)
        assert mp.almosteq(mp.diff(f,0,2)/2,j*j/2+7*mp.zeta(2)-2)
    t=[.625,.71,.79,.86]
    q=faces(.95,.4,t)
    assert np.max(abs(q-faces(.95,.4,t,0))/(1+abs(q)))<1e-11
    rows=json.loads((root/'results/v12ang.json').read_text())['rows']
    for r in rows:
        y=np.array(r['single'])
        assert np.max(abs(y-r['extrapolated'][-1])/(1+abs(y)))<2e-9
        assert np.max(abs(y-r['single20'])/(1+abs(y)))<1e-10
        s=r['spin_omission']
        assert s[1]>4 and abs(s[3]+2*s[1])<1e-10
    y=bywall(.95,.4,20)
    assert np.allclose(y[0],rows[0]['double'],atol=1e-12,rtol=1e-12)
    assert np.allclose(y[1],rows[0]['single'],atol=1e-10,rtol=1e-10)
    v=json.loads((root/'results/v12angv.json').read_text())['rows']
    for r in v:
        x,y=map(np.array,r['grids'][-2:])
        assert np.max(abs(x-y)/(1+abs(y)))<5e-7
    print('wall Gamma, face moments, matched spin-sensitive cap subtraction and v grids pass')
if __name__=='__main__':check()
