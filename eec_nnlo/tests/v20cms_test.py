"""Regression checks for the fully angular-integrated singlet C moment."""
from v20cms import *
from v20cms_four import chart,sample
from v20cms_sphere import sphere,graph
from v20cms_dilog import read,kernel,mp
from v20cms_energy_check import direct
from v20cms_summary import assemble
def load(s):return json.loads((RES/('v20cms_'+s+'.json')).read_text(encoding='utf8'))
def recover(p):
    a,U,V,c,s,t,k=p
    n=np.array([2*t*(1-k*k),2*k*(1+t*t),(1-t*t)*(1-k*k)])/((1+k*k)*(1+t*t))
    evt=np.array([np.array([1.,0.,0.,1.])*U/(2*a),np.array([1,2*c*s,0,c*c-s*s])*V/(2*a),np.r_[1,n]*a/2,np.r_[1,-n]*a/2])
    q=evt.sum(axis=0)
    proj=evt[:,1:]@q[1:]
    return np.column_stack([q[0]*evt[:,0]-proj,evt[:,1:]+np.outer(proj/(1+q[0])-evt[:,0],q[1:])])
def test_four():
    x=np.array([[.4,.31,.27,.68,.72],[.74,.58,.68,.47,.55],[.18,.61,.62,.83,.79]])
    for p,j in chart(x):
        q=np.array([recover(t)for t in p])
        assert np.max(abs(q.sum(axis=1)-[1,0,0,0]))<3.e-14
        ref=four(q,np.ones(len(j)),'long')
        v=sample(p,'long')
        assert np.max(abs(v[:,:6]-ref)/(1+abs(ref)))<3.e-10
def test_sphere():
    f=read()
    assert len(f.pairs)==74 and sum(f.null)==4
    assert max(a-c for a,b,c in graph()['check'])==0
    p=np.asarray(f.p,dtype='float64')
    for v in load('check'):
        x=v['x'];s=sphere(p[None],x,prec=2)[0]
        assert abs(s[0]-float(direct(f,x)))<5e-13
        assert abs(v['raw'][0]-v['raw'][2])<3e-11
        assert abs(v['raw'][1]-v['raw'][3])<3e-11
        assert v['rings'][-1]['delta']<6e-11
def test_energy():
    mp.dps=58
    d=load('dilog');q=load('energy_check')
    assert abs(mp.mpf(d[0]['total'])-mp.mpf(d[-1]['total']))<mp.mpf('1e-35')
    assert abs(mp.mpf(load('dilog_acb')['total'])-mp.mpf(d[-1]['total']))<mp.mpf('1e-43')
    assert abs(mp.mpf(q['exact_coefficients'][-1]['gap']))<mp.mpf('2e-20')
    for a,b,j in [(2,-2,1),(-3,2,1),(1,-2,1),(3,0,1),(3,3,2),(1,2,3),(-2,mp.mpc(2,3),1)]:
        a=mp.mpf(a);b=mp.mpc(b)
        ref=mp.quad(lambda t:mp.log(1-t/a)/(t-b)**j,[0,1])
        assert abs(kernel(a,b,j)-ref)<mp.mpf('1e-48')
def test_total():
    a=load('summary');b=load('hsmooth')[-1];c=load('high')[-1]
    r=assemble(float(a['decimal_H3']),b,c)
    assert abs(r['S']-a['primary']['S'])<1.e-14
    assert abs(r['H3']+r['H4_P']+r['H5_P_from_shift']-r['S'])<1.e-14
    assert abs(r['H4_unitC_error'])<5e-10
    assert abs(r['H4_phase_error'])<2e-8 and abs(r['H5_base_phase_error'])<2e-8
if __name__=='__main__':
    guard()
    for fn in [test_four,test_sphere,test_energy,test_total]:
        fn();print('pass',fn.__name__,flush=True)
