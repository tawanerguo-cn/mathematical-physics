"""Unfold the two F channels into independent lab-frame MCFM kinematics."""
from v20sing_fkernel import *
import singlet_rv as rv
import json,time
def event(z,a,w,t,k):
    D=np.sqrt(1-z+z*a*a);H=1-a*a
    U=H*D*w/(1-w+D*w);V=H*D*(1-w)/(D*(1-w)+w)
    A=np.array([0.,0.,1.]);C=np.sqrt(1-z)/D;S=np.sqrt(z)*a/D
    B=np.array([2*C*S,0,C*C-S*S])
    X=np.array([2*t*(1-k*k),2*k*(1+t*t),(1-t*t)*(1-k*k)])/((1+t*t)*(1+k*k))
    p=np.array([np.r_[1,A]*(U/a),np.r_[1,B]*(V/a),np.r_[1,X]*a,np.r_[1,-X]*a])/2
    Q=p.sum(0)
    E=Q[0]*p[:,0]-p[:,1:]@Q[1:]
    q=p[:,1:]-np.outer((E+p[:,0])/(Q[0]+1),Q[1:])
    return np.column_stack([E,q])
def check(precision='double',seed=77,n=16):
    v=np.random.default_rng(seed).uniform(.11,.87,(n,4))
    v[::2,2]*=-1
    z=.37
    core=values(z,*v.T,precision)
    ev=np.stack([event(z,*r)for r in v])
    A=rv.sym(ev)['F']*2
    B=rv.sym(ev[:,(0,2,1,3)])['F']*4
    C=rv.sym(ev[:,(0,3,1,2)])['F']*4
    ref=np.column_stack([A,(B+C)/2,B,C])
    errs=abs(core[:,:4]-ref)/(1+abs(ref))
    print('check',precision,np.max(errs,axis=0),core[:2,:4],ref[:2],flush=True)
    return dict(precision=precision,seed=seed,n=n,errors=errs.max(axis=0).tolist())
if __name__=='__main__':
    d=[check(p)for p in ('double','long')]
    (ROOT/'results/v20sing_fkernel.json').write_text(json.dumps(d,indent=1)+chr(10),encoding='utf-8')
    assert max(max(w['errors'])for w in d)<1e-9
