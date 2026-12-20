"""Radial, directional, phase-volume and full-channel checks with independent data."""
from v20srr import *
from v20sing_radial import examples
from scipy.special import hyp2f1
import math
def radial_test():
    samples=json.loads((ROOT/'results/v20sing_radial.json').read_text(encoding='utf-8'))['samples']
    data=[];refs=[]
    for (_,s),record in zip(examples(),samples):
        A,B,C,K=s['directions']
        data.append(list(map(float,[s['z'],s['P'],s['L'],*B,*C,*K])))
        refs.append([float(record['channels'][k]['value'])for k in CHANNELS])
    errors={}
    for n in (16,24,40,64):
        v=batch(.5,data,n,direct=True)
        w=batch(.5,data,n,direct=True,slow=True)
        errors[n]=dict(max_abs_by_shape=abs(v[:,:3]-refs).max(1).tolist(),slow_max_abs_by_shape=abs(w[:,:3]-refs).max(1).tolist())
    assert max(errors[40]['max_abs_by_shape'])<1.e-7
    return errors
def profile(z):
    pts=net(13,491833)
    first=batch(z,pts,24)
    second=batch(z,pts,40)
    slow=batch(z,pts[:512],40,slow=True)
    high=batch(z,pts,64)
    out=dict(phase_target=float(hyp2f1(3,3,8,z)/322560),
             n=8192,means=[x[:,:4].mean(0).tolist()for x in (first,second,high)],
             delta_24_40=abs((first-second)[:,:3]).mean(0).tolist(),
             delta_40_64=abs((high-second)[:,:3]).mean(0).tolist(),
             slow_samples=512,slow_max_abs=abs((second[:512]-slow)[:,:3]).max(0).tolist())
    return out
def full(z,m=17,rep=8):
    old=json.loads((ROOT/'results/v20sing_rr_high.json').read_text(encoding='utf-8'))['points'][z]['five']
    stats=estimate(z,m=m,n=40,rep=rep,seed=782915)
    ref=component(old['mean'])
    err=dict(zip(CHANNELS,old['stderr'][:3]));err['total']=old['se']
    pulls={c:(stats['mean'][c]-ref[c])/math.hypot(stats['se'][c],err[c])for c in ref}
    print(z,stats['seconds'],stats['mean'],stats['se'],pulls,flush=True)
    return dict(current=stats,reference=ref,reference_se=err,standardized=pulls)
if __name__=='__main__':
    report=dict(scope='Vector-singlet R_P with multiplicities. Error estimates are scramble scatter only.',
                radial=radial_test(),points={})
    for z in ('0.5','0.37'):
        report['points'][z]=dict(shape_test=profile(float(z)),**full(z))
        (ROOT/'results/v20srr_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
