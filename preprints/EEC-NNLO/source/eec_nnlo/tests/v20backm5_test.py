"""Exact regression of the backward m=5 RV residue, including nonzero summands."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5_audit import certificate
from v20backm5 import read,results,solve,name,regular,sp

def test_fan_and_sum():
    S=certificate()
    S['nonzero_group_coefficients']=list(map(list,S['nonzero_group_coefficients']))
    assert S==read(results/'v20backm5_audit.json')
    assert (S['axes'],S['unshifted'],S['lp_keys'])==(325,64,13508)
    T=read(results/'v20backm5_sum_0.json')
    assert (T['cut'],T['slope'],T['stop'])==('RV',5,0)
    assert T['groups']==T['agreed']==list(range(31))
    assert T['xi']==T['y']==[]
    assert regular()[:4]==[1,0,-7*sp.pi**2/12,33*sp.zeta(3)]

def test_replay():
    for i in (0,2,19):
        data=solve(i,stop=0)
        assert data['terms']==read(name(i,False,0))['terms']
        assert data['terms']

if __name__=='__main__':
    test_fan_and_sum()
    test_replay()
    print('RV m=5: all 231 rays, 31 groups, two orders, through b^0')
