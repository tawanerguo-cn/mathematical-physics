"""Massive antenna, phase maps, CDR poles and full-moment checks."""
import json,numpy as np
from primary_match import *
from primary_slice import primitive,integrated,counter
from primary_fixed import ROOT,dot,qmc
from primary_h import phase,projected,endpoint,ppquad
from primary_boundary import obs
from primary_local import kin,local,correlated,integrand
from primary_sub import observable
from abrr_virt_check import transition
from ibp_raw import density
from ibp_vv import hard
from scipy.integrate import dblquad

def finite(Y,Z):
    Y=mp.mpf(Y);Z=mp.mpf(Z);S=1-Y-Z
    b=mp.mpf(2)/3;P=mp.pi**2;w=mp.log(S);l=mp.log(Y*Z)
    T=Y/Z+Z/Y+2*S/(Y*Z);T1=-Y/Z-Z/Y-2
    h=hard(Y,Z,S)[0]
    H=h[0]-(-8+7*P/6+3*w-w*w)*T
    assert abs(H/T-transition(float(S),float(Y),float(Z)))<1e-11
    def add(k):
        M=mp.exp(mp.euler*k-(l+w)*k)/mp.gamma(1-k)
        I=S**(-k)*mp.exp(mp.euler*k)*mp.gamma(1-k)**2/mp.gamma(3-3*k)*(4-12*k+10*k*k-4*k**3)
        B=S**(-2*k)*(-mp.mpf(1)/3-14*k/9+(-407*mp.mpf(1)/54+11*P/18)*k*k+
                 (-11753*mp.mpf(1)/324+77*P/27+134*mp.zeta(3)/9)*k**3)
        return M*((T+T1*k)*(B-k*k/2+b*(I+2-(2*w-3)*k))-b*k*k*(h[0]+k*h[1]))
    corr=mp.diff(add,0,3)/6
    val=density(Y,Z,S)[3]+corr
    ref=T*(w*P/6+146*w/27+8*l/3-7*P/18+37*mp.zeta(3)/9-mp.mpf(5867)/324)-H*l/3
    return abs(val-ref)/T

def check():
    mp.mp.dps=46
    assert proof()['residual']==['0']*4
    out={'finite_VV_scaled':max(float(finite(y,z)) for y,z in [('.13','.35'),('.001','.99'),('.55','.05')])}
    assert out['finite_VV_scaled']<1e-32
    for x in [.0004,.05,.3,.6]:
        raw=lambda B,A:(A*B-x)*(A**-2+B**-2)+2*(1+x)*(1+x-A-B)/(A*B)
        d=dblquad(raw,x,1,lambda a:x/a,lambda a:1+x-a,epsabs=1e-10,epsrel=1e-10)[0]
        m=mp.mpf(x)
        assert abs(mp.diff(primitive,m)*m-massive(m))<mp.mpf('1e-40')
        assert abs(primitive(1)-primitive(m)-float(integrated(np.array([x]))[0]))<1e-10
        out['Antenna_'+str(x)]=float(abs(massive(m)-d))
        assert out['Antenna_'+str(x)]<1.e-8
    assert counter(.5,1.)==0
    v=qmc.Sobol(8,seed=9104).random_base2(6)
    t,r,a=v[:,:3].T
    z=.5
    for mix in [False,True]:
        l=t*0+1e-8
        u=r if mix else 1-l
        p=phase(t,u,z,l,a,mix)
        assert np.max(abs(dot(p,p)))<1e-13
        assert np.max(abs(p.sum(1)-[1.,0,0,0]))<1e-14
        B=endpoint(t,u,z,mix)
        C=projected(t,u,z,l,a,mix)
        dev=np.max(abs((C-B)/B[:,0,None]))
        out['massless_'+str(mix)]=dev
        assert dev<.01
    p4,p5,K,S,u,x,y=kin(v,.22)
    for r in [p4,p5]:
        p=r[:,[0,1]+([4] if len(r[0])==5 else [])]
        W,R=correlated(p,K,r[:,2])
        err=np.max(abs(obs(r)-obs(r[:,2:4])-W-R))
        assert err<1e-11
        out['PS_variance_'+str(len(r[0]))]=err
    q=np.full(len(v),1e-8)
    delta=np.max(abs(local(v,q)-local(v,0.)))
    ratio=np.max(abs(local(v,q*.01)-local(v,0.)))/delta
    assert abs(ratio-.01)<.002
    out['mass_residual_ratio']=float(ratio)
    assert np.isfinite(integrand(v)).all()
    data=lambda k:json.loads((OUT/(k+'.json')).read_text())
    H=data('primary_h')['points']
    assert max(abs(r['Hps_pull']) for r in H)<3
    assert max(abs(q['born_pull']) for r in H for q in r['PS'])<3
    assert max(abs(r['PP'][-1]['mean'][0]-r['Bpp'])/max(1.,abs(r['Bpp'])) for r in H)<1e-6
    np.testing.assert_allclose(ppquad(.5,56,1),H[4]['PP'][0]['mean'],atol=1e-8)
    ch=data('primary_h_check')
    assert np.max(np.abs([r['PPdiff'] for r in ch]))<1e-6
    assert np.max(np.abs([r['PS_pull'] for r in ch]))<3
    base=data('primary_boundary')
    assert np.max(np.abs(base['pull']))<3
    r=data('primary_refine')
    assert len(r['raw']['samples'])==32
    loc=np.array(r['raw']['samples'])
    np.testing.assert_allclose(loc[:,3:]+6*(loc[:,:3]-r['ref']),r['controlled']['samples'])
    m=np.genfromtxt(OUT/'EEC_CF2Tnf_moments.csv',delimiter=',',names=True)
    np.testing.assert_allclose(m['CF2Tnf_estimate'],[154.268196519,106.640496219,102.320651944],rtol=1e-8)
    np.testing.assert_allclose(np.sqrt(np.diag(data('primary_cov')['cov'])),m['mc_se'])
    assert np.all(abs(m['CF2Tnf_estimate']-m['EERAD_cut6'])<3*m['EERAD_cut6_err'])
    print(out)
    (OUT/'primary_match_checks.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':check()
