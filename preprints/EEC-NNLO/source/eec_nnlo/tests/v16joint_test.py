from v16joint_gate import verify
from v16joint_weight import radial,np,mp,json,root,pts
from v16joint import sharp,smooth
def checks():
    def table(name):return {float(k):v for k,v in json.loads((root/("results/"+name+".json")).read_text()).items()}
    verify()
    model=table('v16joint_weight');g=pts('v13cs');raw=table('v16joint_sector')
    err=[]
    for z,v in model.items():
        u=np.array(v['exact_model'])
        exact=g[z]['T0']*np.array([2/3,4/5,7/30,0,0])
        assert np.max(abs(u[:,0]-exact)/(1+abs(exact)))<1e-11
        assert v['variation']<1e-9
        t=np.array(v['transfer'])
        assert np.max(abs(t[:,2]-u[:,2]*np.pi**2/6-u[:,0]*np.pi**4/180)/(1+abs(t[:,2])))<1e-12
        r=raw[z]
        high=np.array(r[max(r,key=int)])
        err.append(np.max(abs(high-u)/(1+g[z]['T0']),axis=0))
    print('Wm sector vs projection, max error over 1+T0',np.max(err,axis=0))
    assert np.all(np.max(err,axis=0)<[.001,.01,1.])
    u=np.array(model[.5]['exact_model'])
    y=np.array(radial(mp.mpf('.5'),mp.mpf('1.e-10')),float)
    assert max(abs(y-u[:,0]-1e-10*u[:,1]))<1e-13
    a=json.loads((root/'results/v16joint.json').read_text())
    for k,scale in [('triple','S'),('joint','w')]:
        v=[np.array(t['err']) for t in a[k] if t[scale]==1e-7]
        print(k,np.max(v,axis=0))
        assert np.max(v)<.002
    assert smooth(.3,1.7)==.15 and sharp(.3,1.7)==0
    print('v16 shared soft orientation, CDR transfer and on-shell corners passed')
if __name__=='__main__':checks()
