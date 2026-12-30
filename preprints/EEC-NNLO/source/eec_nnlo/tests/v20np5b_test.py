"""Regression checks for the detector-triangle transport and pole-free assembly."""
from v20np5b import np,integrand,root
from v20np5b_check import permutation_logs,compare
from v20np5b_series import block
from v20np5b_qpair import points,conditional,DEFAULT
from v20np5 import read,unit
from v20np5b_summary import aggregate,half
from v20np5b_table import combine

def check_maps():
    s=np.array([1.e-6,1.e-3,.04,.3])
    v=np.array([.25,.38,.5,.75])
    for p in (1.3,2.1):
        y,g=conditional(v,s,p)
        h=1.e-6
        a,b=[conditional(v+d,s,p)[0] for d in (-h,h)]
        np.testing.assert_allclose((np.log(b)-np.log(a))/(2*h),g,rtol=1.e-8)
    for z in (.25,.5,.75):
        # With zero profile exponent, choose a closed-form inverse of the
        # two independent conditional maps and compare to the original kernel.
        nodes=np.array([[.33,.26,.43,.23,.6],[.81,.46,.71,.84,.37]])
        pars=(1,1,1,1,1,0)
        u=nodes.copy()
        u[:,[1,3]]=np.log1p(nodes[:,[1,3]])/np.log(2.)
        q=points(z,u,pars=pars,wide=True)
        baseline=unit(z,nodes,powers=(1,1,1,1,1),wide=True)
        # Remapping a q-independent contribution must leave its density one.
        # The rest is multiplied by the radial derivative.
        jac=np.log(2.)*(1+nodes[:,1])
        a=baseline[:,:,:,2:]
        corner=np.log(2.)*a.copy()
        corner[:,:,:,1]+=np.log(2.)**2/2*np.array([2.,1.,2.])[None,:,None]*a[:,:,:,0]
        baseline[:,:,:,:2]=corner+(baseline[:,:,:,:2]-corner)*(np.log(2.)*(1+nodes[:,3]))[:,None,None,None]
        np.testing.assert_allclose(q/jac[:,None,None],baseline.sum(1),rtol=5.e-10,atol=1.e-8)
def check_transport():
    for c in (1,2):
        row=[1,0,1,31,1.0,.94,1.1,.36,.28,.16,0,1.73,2.21]
        y=compare(row,color=c)[0]
        assert abs(y[0]*y[2]-y[1])<1.e-12
        np.testing.assert_allclose(y[4:6],permutation_logs(row)[1],atol=1.e-6)
        d=read('v20np5b_check' if c==2 else 'v20np5b_ffa_check')
        assert d['kernel']<1.e-11 and d['points']==144
        assert max(a['log'] for a in d['transport'])<1.e-6
        assert max(a['max'] for a in d['near'] if a['t']==a['u'])<1.e-5
        A=block(1,4,0,2,color=c)
        B=[block(1,4,j,1,color=c) for j in range(2)]
        assert abs(A['sum']-sum(d['sum'] for d in B))<1.e-11
        for z in (.25,.5,.75):
            v,e=integrand(z,np.array([[.23,.45,.15,.63,.44,.28,.9,.3]]),color=c)
            assert np.isfinite(v).all() and np.max(e)<1.e-3
def check_results():
    h=half(aggregate());assert abs(h['total']-437.72507569066)<1.e-7
    d=read('v20np5b_table')
    assert len(d['points'])==6
    for r in d['points']:
        a=r['result'];c=['FFF','FFA','FAA'].index(r['color'])
        q=combine(r['z'],c)['result']
        for k in ('total','H3','H4','H5','B','Qpair','shift'):
            assert abs(a[k]-q[k])<1.e-8
        assert abs(a['H5']-a['B']-a['Qpair']-a['shift'])<1.e-8
        assert abs(a['total']-a['H3']-a['H4']-a['H5'])<1.e-8
        assert a['scramble_se']>0
    d=read('v20np5b_diagnostics')
    assert abs(d['tails']['B']['raw']-d['tails']['B']['strict'])<1.e-3
    assert abs(d['tails']['Qpair']['per_rep_conditional'][1])<1.
    assert abs(d['triple_reference']['mean'][0])<3*d['triple_reference']['se'][0]
if __name__=='__main__':
    check_maps();check_transport();check_results()
    print('Detector-triangle maps, colour kernels, series slices and six assemblies OK.')
