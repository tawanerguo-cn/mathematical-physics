"""Replay one problematic GG node with both radial choices and both precisions."""
import numpy as np
from v20np5fa_scan import cells,evaluate,groups,density
from v20np5fa_kernels import load,save

def replay(src,no_gate,measured_scale,long):
    z=src['z']
    d=groups(cells(True,False))[2]
    d=d[(d[:,5]==0)|(d[:,6]==0)]
    beta=src['beta'][2]
    x=np.array([src['worst'][2]])
    u=x[0,4]
    v=u**beta
    w=(1-u)**beta
    x[0,4]=v/(v+w)
    jac=beta*(u*(1-u))**(beta-1)/(v+w)**2
    mode=src['mode'][2]
    if no_gate:mode&=~8
    if measured_scale:mode&=~32
    tiny=1e-40 if long else 1e-30
    def f(c):
        y=evaluate(z,c,x,split=True,mode=mode,power=src['power'],long=long,tiny=tiny)
        return y[0]*jac/2**src['n']
    val=np.array([f(c)for c in d])
    amp=val.sum(1)[:,-1]
    assert np.max(abs(val.sum(0)-f(d)))<1.e-6
    order=np.argsort(-abs(amp))[:6]
    return dict(mode=mode,no_gate=no_gate,measured_scale=measured_scale,tiny=tiny,
        long=long,GG_total=float(amp.sum()),GG_mask15=float(val[:,15,-1].sum()),
        leading=[dict(chart=d[i].tolist(),contribution=float(amp[i]))for i in order])

def run():
    name='bulk_edgeprobe_0.99_12_81513'
    src=load(name)
    raw=np.array([src['worst'][2]])
    V=density(src['z'],raw,modes=src['mode'],power=src['power'],beta=src['beta'])
    finite=float(V[:,:,:,4].sum()/2**src['n'])
    assert abs(finite-src['peak'][2][2])<1.e-5
    out=[replay(src,a,b,c)for a in (False,True)for b in (False,True)for c in (False,True)]
    assert abs(out[0]['GG_mask15']-src['peak'][2][14])<1.e-5
    ans=dict(scope='Contribution to a single 4096-point block. Each energy map changes the correspondence of points.',
             source=name,raw_point=raw[0].tolist(),all_groups_raw_finite=finite,variants=out)
    print([(x['mode'],x['long'],x['GG_total'],x['GG_mask15'])for x in out],flush=True)
    save('gate',ans)
    return ans
if __name__=='__main__':run()
