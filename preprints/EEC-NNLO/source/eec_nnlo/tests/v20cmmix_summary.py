"""Rebuild the matching identity and the errors using the raw archived replicas."""
from v20cmmix import read,np
from math import pi,log
def run():
    tab=read('v20cmmix_summary')
    ctr=read(tab['sources'][0]);emp=read(tab['sources'][2])
    ap=np.array(ctr['ap']);disk=np.array(ctr['face'])-ctr['face_ap']
    counter=sum(np.asarray(x)for k,x in ctr.items()if k.startswith(('neg','tri_','OD_','disjoint')))
    np.testing.assert_allclose(counter,ctr['counter'],rtol=2e-12)
    end=np.convolve(emp['B'],emp['U'])[:5]-.25*np.convolve(emp['A'],emp['T'])[:5]
    np.testing.assert_allclose(end,emp['R'],atol=2e-12)
    net=ap+disk+counter+end
    assert np.max(abs(net[:4]))<4e-5
    np.testing.assert_allclose(net,tab['grids']['net_fine'],atol=2e-10)
    assert abs(emp['T'][2]-(pi*pi/3+44*log(2)/3-67/9))<1e-12
    zeta3=1.2020569031595942854
    K=(.625-pi*pi/6)*emp['T'][2]+17/12+pi*pi/4-31*zeta3/2+29*pi**4/180
    assert abs(K-emp['K'])<1e-12
    names=[k for k,v in tab['scrambles'].items()if v['config']['n']==18]
    y=np.array([[p['value'] for p in read(name)['rows']]for name in names])
    assert y.shape==(2,8)
    assert abs(tab['stderr']-np.sqrt(y.var(axis=1,ddof=1).sum()/32))<1e-12
    assert abs(tab['H5_3g']-net[4]-y.mean())<1e-9
    print('C moment',tab['H5_3g'],'scramble SE',tab['stderr'],'pole maximum',max(abs(net[:4])))
if __name__=='__main__':run()
