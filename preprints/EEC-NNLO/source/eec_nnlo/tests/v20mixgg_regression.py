"""Regression on mixed spin, poles and the two independent GG maps."""
from v20mixgg import ROOT,np,json,qmc,batch,local
from v20mixgg_summary import get
def test(z,tab):
    a=tab['points'][str(z)]
    q=qmc.Sobol(7,scramble=True,seed=500890).random_base2(8)
    aug=[]
    for j in range(4):
        c=q.copy();c[:,5]=(c[:,5]+j/8)%1
        aug.append(local(c,z)[:,4:8,0])
    harm=np.max(abs(aug[0]-aug[1]+aug[2]-aug[3])/(1+abs(aug[0])+abs(aug[2])))
    assert harm<1e-11
    mode=4027 if z>.5 else 3003
    first=batch(q,z,mode=443);other=batch(q,z,mode=mode)
    assert np.array_equal(first[:,4],other[:,4])
    ref=batch(q,z,mode=mode,prec=True,tiny=1e-44)
    diff=np.max(abs(ref-other)/(1+abs(ref)))
    assert diff<1e-4,diff
    y=a['mean']
    width=a['stderr'][3]
    pilot=a['comparison']['controlled']
    cvpull=(y[3]-pilot['mean'])/np.hypot(width,pilot['stderr'])
    assert abs(cvpull)<5
    r={}
    for label in ('comparison','production','angular'):
        u=a[label]
        g=u['direct']
        pulls=(np.array(g['mean'][:3])-y[:3])/g['stderr'][:3]
        assert np.max(abs(pulls))<7,(z,label,pulls)
        r[label]=pulls.tolist()
    d=np.max(abs(np.array(a['ij'])+a['gamma_i']-y))
    assert d<1e-10
    return dict(psi_spin2=float(harm),long_vs_double=float(diff),pilot_pull=float(cvpull),direct_pole_pulls=r)
if __name__=='__main__':
    tab=get('v20mixgg.json')
    checks={str(z):test(z,tab)for z in (.25,.5,.75)}
    (ROOT/'results/v20mixgg_regression.json').write_text(json.dumps(checks,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(checks,flush=True)
