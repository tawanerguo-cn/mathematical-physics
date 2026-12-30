"""Normalization and interpolation checks for the RR-D integrand."""
import sys,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from v5d5_scan import ptr,lib,CUTS,sample
from v5d5_summary import H,Z,read,se
import cdrq5
def measure(p):
    a,b=np.triu_indices(5,1)
    n=p[:,:3]/p[:,3,None]
    z=((n[a]-n[b])**2).sum(1)/4
    t=np.log(z/(1-z))
    w=2*p[a,3]*p[b,3]
    out=[]
    for h in H:
        for v in Z:
            r=((t-np.log(v/(1-v)))/h)**2
            out.append(w@(np.exp(-r/2)*(r*r-10*r+15)/(8*np.sqrt(2*np.pi)*v*(1-v)*h)))
    for k in range(5):
        out.append(w@(2*z**(k+1)*(1-z)))
    return np.array(out)
def points():
    worst=dict(real=0.,momentum=0.,angular=0.,mass=0.,phase_weight=0.)
    rng=np.random.default_rng(38560)
    # Every channel exercised, and every seventh channel independently contracted.
    for k in range(56):
        x=rng.uniform(.22,.78,9);x[0]=(k+.5)/56
        p=np.empty((5,4));s=np.empty((5,5));r=np.empty(66)
        lib.testpoint(ptr(x),ptr(p),ptr(s),ptr(r))
        if k%7==0:
            a,b=cdrq5.numeric(list(s[np.triu_indices(5,1)]))
            worst['real']=max(worst['real'],abs(r[0]/(a/8+b/4)-1))
        worst['mass']=max(worst['mass'],abs(np.linalg.norm(p[:,:3],axis=1)-p[:,3]).max())
        worst['momentum']=max(worst['momentum'],abs(p.sum(0)-[0,0,0,1]).max())
        worst['angular']=max(worst['angular'],abs(r[34:]-measure(p)).max())
        direct=sample(x[None,:],mode=0,cuts=np.array([0.]))[0]
        worst['phase_weight']=max(worst['phase_weight'],
                            np.max(abs(direct[:-1]-r[2:34]*r[1])/(1+abs(direct[:-1]))))
    assert max(worst.values())<1e-8,worst
    return worst
def narrow_check():
    from scipy.stats import qmc
    x=qmc.Sobol(9,seed=824601).random_base2(13)
    y=sample(x,mode=4)[:,:-1]
    mask=np.any(y!=0,axis=1)
    assert mask.any()
    a=sample(x[mask],mode=2)[:,:-1]
    b=sample(x[mask],mode=5)[:,:-1]
    err=np.max(abs((b-a)-y[mask])/(1+abs(a)+abs(b)))
    assert err<1e-7,err
    return dict(active=int(mask.sum()),scaled_residual=err)
def shell_check():
    from scipy.stats import qmc
    x=qmc.Sobol(9,seed=824601).random_base2(11)
    a=sample(x,mode=5,cuts=np.array([1e-8,1e-7]))
    b=sample(x,mode=6,cuts=np.array([1e-8]))[:,:-1]
    active=np.any(b!=0,axis=1)
    err=np.max(abs(a[:,:32]-a[:,32:64]-b)/(1+abs(a[:,:32])+abs(a[:,32:64])))
    assert active.any() and err<1e-8,err
    return dict(active=int(active.sum()),scaled_residual=err)
def audit_real():
    # Same rounded invariants, independent high-precision spin sum before subtraction.
    from mpmath import mp
    out=[]
    with mp.workdps(55):
        for name in ['gate','shell','']:
            path=ROOT/'data'/('v5d5'+('_'+name if name else '')+'.jsonl')
            data=[json.loads(line) for line in path.read_text().splitlines()]
            for d in sorted(data,key=lambda d:-d['peak'][13])[:2]:
                x=np.array(d['pk'][0]);p=np.empty((5,4));s=np.empty((5,5));r=np.empty(66)
                lib.testpoint(ptr(x),ptr(p),ptr(s),ptr(r))
                S=list(map(mp.mpf,s[np.triu_indices(5,1)]));a,b=cdrq5.numeric(S)
                rel=float(r[0]/(a/8+b/4)-1)
                assert abs(rel)<1e-6,rel
                out.append(dict(file=path.name,seed=d['seed'],peak=d['peak'][13],
                           ymin_original=float(min(S)),relative_real=rel))
    return out
def global_check():
    raw,c,v,vol=read(ROOT/'data/v5d5.jsonl')
    assert c==list(CUTS) and np.isfinite(v).all()
    assert abs(vol.mean()-1/144)<6*se(vol)
    return dict(total=len(raw)*2**raw[0]['power'],mean=vol.mean(),SE=se(vol),target=1/144)
if __name__=='__main__':
    out=dict(points=points(),volume=global_check(),narrow=narrow_check(),shell=shell_check(),real_peak_audit=audit_real())
    print(json.dumps(out,indent=2))
    if '--save' in sys.argv:
        (ROOT/'results/v5d5_check.json').write_text(json.dumps(out,indent=2)+'\n')
