"""Fast regression. The full callback audit is run by src/v14a.py."""
from v14a import ROOT,json,mp,dalitz,spectator,by_triangles,angular_moment,rays,symbolic

def test_v14a():
    data=json.loads((ROOT/'results/v14a.json').read_text())
    assert data['symbolic']==symbolic()
    d=data['direct']
    assert d['n']==192 and d['exterior']==94 and max(d['maximum'])<2e-11
    obs=rays()
    for key,rows in obs.items():
        for u,v in zip(rows,data['rays'][key],strict=True):
            assert max(abs(a-b)/(1+abs(a)) for a,b in zip(u,v,strict=True))<1e-12
    for name in ('high','exterior','joint'):
        row=obs[name][-1]
        assert abs(row[1])>2 and abs(row[-2])<1.e-7
    assert abs(obs['gg'][-1][-2])<2e-7
    assert abs(obs['cap'][-1][3])>1.e28 and abs(obs['cap'][-1][-2])<1
    for name in ('soft_low','soft_high','joint'):assert abs(obs[name][-1][-1])<1e-12
    with mp.workdps(35):
        exact=mp.mpf(5)/2+28*mp.zeta(2)-48*mp.zeta(2)*mp.log(2)-4*mp.zeta(3)
        for name in ('merged_soft','projected_numeric'):
            assert abs(mp.mpf(data['integrals'][name])-exact)<mp.mpf('1e-30')
        assert abs(by_triangles(96)-exact)<3e-8
        assert abs(angular_moment(128)-exact)<5e-9
        assert len(data['angles'])==9
        for row in data['angles']:
            assert mp.mpf(row['scaled_difference'])<mp.mpf('1e-27')
        z=mp.mpf('.5')
        assert abs(spectator(z)-dalitz(z))<mp.mpf('1e-26')
        assert abs(dalitz(z)-mp.mpf(data['angles'][4]['dalitz']))<mp.mpf('1e-26')
if __name__=='__main__':
    test_v14a()
    print('A5 combined hard pole, soft projection, angular densities and rays passed')
