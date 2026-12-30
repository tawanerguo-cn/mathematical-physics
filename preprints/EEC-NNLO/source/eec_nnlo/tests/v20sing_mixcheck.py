"""Check the inverse-kinematics mixed box GPL projection against spinors."""
from v20sing_mix import *
from v20sing import cut4
import numpy as np

def raw(t,q,z,y,nphi,fast=False):
    y=np.asarray(y)
    v=t*t*q;e=(1-t)*(1-t*q)
    h=(1+v-e)/2;L=t*(1-q)/2
    cy=(h-1+e/y)/L
    sy=np.sqrt(1-cy*cy)
    # Choosing p3 as the polar axis leaves an azimuth of the measured quark.
    c=1-2*z;s=2*np.sqrt(z*(1-z))
    phi=(np.arange(nphi)+.278)*2*np.pi/nphi
    N=np.stack([s*np.cos(phi),s*np.sin(phi),c+0*phi],axis=1)
    K=L*np.stack([sy,0*y,cy],axis=1)
    x=v/(h-K@N.T)
    a=np.concatenate([x[:,:,None]/2,x[:,:,None]*N/2],axis=2)
    b=np.concatenate([np.full((len(y),1),h),K],axis=1)[:,None,:]-a
    c0=np.zeros_like(a);c0[:,:,0]=c0[:,:,3]=y[:,None]/2
    d0=np.array([1,0,0,0])-a-b-c0
    p=np.stack([a,b,c0,d0],axis=2).reshape(-1,4,4)
    u=cut4(p,fast)[:,0].reshape(x.shape)
    return np.mean(x**3*y[:,None]/v*u,axis=1)
def check(t,q,z):
    T=time.perf_counter()
    ctx.cap=44;ctx.dps=86
    f=Mixed(t,q,z)
    out=dict(t=str(t),q=str(q),z=str(z),phi_nodes=1024)
    nodes=[1-t+Q(i,17)*t*(1-q)for i in (1,5,9,13,16)]
    y=list(map(float,nodes))
    vals=[f.point(P0)for P0 in nodes]
    phi=raw(float(t),float(q),float(z),y,1024,True)
    out['angles']=[dict(y=str(w),formula=v.real.str(26),spin=s,scaled=abs(float(v.real)-s)/(1+abs(s)))for w,v,s in zip(nodes,vals,phi)]
    print(out['angles'],flush=True)
    out['cuts']=[a.real.str(17)for a in f.cuts()]
    low=f.value()
    ctx.cap=76
    high=f.value(.42)
    out.update(low=low.real.str(28),high=high.real.str(28),difference=float(abs(high-low)),negative=f.bad,seconds=time.perf_counter()-T)
    print(out['low'],out['high'],out['difference'],f.bad,out['seconds'],flush=True)
    return out
if __name__=='__main__':
    rows=[check(Q(16,25),Q(9,50),Q(1,2)),check(Q(4,5),Q(1,10),Q(37,100)),check(Q(11,20),Q(3,8),Q(3,4))]
    (root/'results/v20sing_mixcheck.json').write_text(json.dumps(rows,indent=1)+chr(10),encoding='utf-8')
    assert max(r['difference'] for r in rows)<1e-9
    assert max(a['scaled']for row in rows for a in row['angles'])<5e-10


