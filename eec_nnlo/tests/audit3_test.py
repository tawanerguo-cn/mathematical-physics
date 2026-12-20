"""Projection algebra, rotation and channel-specific checks; no large integration."""
from audit3_analyze import A_B,lp,read,N,weight,gl_input,endpoint_array,beta_project,se,mean
from audit3_lp import hcollinear,rg,D,b,prediction
from audit3_mc import rotate_chart,real
from primary_local import kin,integrand
from primary_beta import basis
from scipy.stats import qmc
from scipy.special import comb
import math
import numpy as np
import csv,json
def pressure():
    hcollinear()
    rg()
    for name,p in prediction().items():
        assert (p['residual']+p['det']+p['B1p5']-p['full']).expand()==0
    for n in [1,2,3,5,10]:
        a,v=A_B(n,6)
        for k in range(6):
            ref=sum((-1)**(k+j)*math.factorial(k)*math.comb(n,j)*j**(-k-1) for j in range(1,n+1))
            assert math.isclose(ref,a[k],abs_tol=2e-11)
            assert math.isclose(v[k],(-1)**k*math.factorial(k)/n**(k+1))
    t=np.linspace(.0001,.9999,61)
    for j,n in enumerate(N[N<=10]):
        coeff=np.array([sum(math.comb(k,l)/math.comb(8,l) for l in range(int(n)-1))/(-54) for k in range(9)])
        assert np.max(np.abs(6*t*(1-t)*(basis(t)@coeff)-weight(t)[:,len(N)+j]))<3e-14
    a=qmc.Sobol(8,seed=1205891).random_base2(13)
    v,j=rotate_chart(a,1.75)
    assert abs(j.mean()-1)<.01
    # Reconstruct the polar cosine of a in the q-K rest frame from the lab momenta.
    for lam in (0.,.35):
        p4,p5,K,S,u,x,y=kin(v,lam)
        E=K[:,0];k=K[:,3]
        ca=2*((1-E)*p5[:,0,3]+k*p5[:,0,0])/S/(1-y)
        cp=2*v[:,1]-1
        l=(1-x-y)/(1-x);g=y/(1-x)
        ct=(l-x*g)/(1-y);st=2*np.sqrt(x*l*g)/(1-y)
        ref=ct*cp-st*2*np.sqrt(v[:,1]*(1-v[:,1]))*np.cos(2*np.pi*v[:,4])
        assert np.max(abs(ca-ref))<1.e-10
        assert abs(np.mean(j*ca**2)-1/3)<.01
    # W_2=-z(1-z) versus the original exact daughter subtraction for W_0'=6 z(1-z).
    val=real(a[7:23],-1.75)[:,[0,2*len(N)]]
    ref=-integrand(v[7:23])[:,[0,3]]*j[7:23,None]/6
    assert np.allclose(val,ref,rtol=1e-8,atol=1e-8)
    ref=list(csv.DictReader((D/'EEC_CF2Tnf_moments.csv').open()))
    g=gl_input(216)
    for k,name in enumerate(['V','D3','F0','minus2X']):
        assert np.max(abs(g[k,:,0]+float(ref[0][name])/6))<2e-5
    print('RG, H0, endpoint moments, Bernstein map, rotation, event weights and deterministic terms OK')
def analyse(tag):
    d=read('audit3_cov_'+tag)
    y=np.array(d['replicates'])
    assert np.max(abs(y[:,0,0]-y[:,1,0]))<1e-10
    c=np.array(d['covariance'])
    assert np.max(abs(c-np.cov(y.reshape(len(y),-1).T)/len(y)))<1e-10
    rows=list(csv.DictReader((D/('audit3_endpoint_'+tag+'.csv')).open()))
    def maxdev(k):return max(abs(float(q[k])) for q in rows if q[k])
    def maxpull(k):return max(abs(float(q[k+'_dev'])/float(q[k+'_se'])) for q in rows)
    obs=dict(beta=maxdev('beta_pull'),GL=maxdev('GL_216_140'),NLO=maxdev('NLO_dGL'),F0=maxpull('F0'),B=maxpull('B1p5'))
    assert obs['GL']<.02 and obs['NLO']<1.e-6
    print(tag,obs)
    return obs
if __name__=='__main__':
    pressure()
    import sympy as s
    fp=read('audit3_fp')
    x=s.sympify(fp['Bqq_contact_difference'])
    assert abs(float(x)-1.2708639614044152)<1.e-13
    core=s.sympify(fp['1']['M_minus_2X']['expr'])
    assert not core.free_symbols
    assert abs(float(core)+35.60722790128695)<1.e-12
    assert s.sympify(fp['0']['M_minus_2X']['expr']).coeff(s.Symbol('J_FFf'))==-s.Rational(1,16)
    for row in read('audit3_numfp'):
        if row['n']==216 and row['through']==1:
            assert max(map(abs,row['error']))<2.e-7
    print('Exact contact projections and subtracted angle integrals OK')
    tags=[t for t in ['pilot','tune','main','dual'] if (D/('audit3_cov_'+t+'.json')).exists()]
    assert 'main' in tags
    q={tag:analyse(tag) for tag in tags}
    (D/'audit3_diagnostics.json').write_text(json.dumps(q,indent=1)+'\n')
