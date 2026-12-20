from v13wall import *
from v13wall_tail import tail,analytic,mp
import v12ang
def scaled(a,b):
    return np.max(abs(np.array(a)-np.array(b))/(1+abs(np.array(b))))
def check():
    d=json.loads((root/'results/v13wall.json').read_text())
    for r in d['samples']:
        assert scaled(r['extrapolated'][-1],r['wall'][1])<1.1e-8
        assert scaled(*[a['value'] for a in r['energy'][-2:]])<4e-9
    assert scaled(*[a['value'] for a in d['patch']['grids'][-2:]])<2e-8
    w=[.55,.68,.77]
    z,v=.95,.4
    assert scaled(bywall(z,v,w[::-1],.36,.93,20),d['samples'][0]['wall'])<1e-8
    t=[.44,.69,.83,.89]
    assert scaled(faces(z,v,t,w),faces(z,v,t,w,0,80))<1e-10
    assert scaled(faces(z,v,t,[2/3]*3),v12ang.faces(z,v,t))<1e-11
    d=json.loads((root/'results/v13wall_tail.json').read_text())
    with mp.workdps(60):
        for r in d['patch']:
            assert scaled(analytic(r['z']).astype(float),r['quadrature'])<1e-10
    for r in d['tests']:
        a=tail(r['z'],r['v'],r['w'])
        b,c=np.array(r['TP'][-2:])
        assert scaled(a,(10*c-b)/9)<1e-7
    print('general Dalitz AP, cap extrapolation, central strip and lower-end coefficient pass')
if __name__=='__main__':check()
