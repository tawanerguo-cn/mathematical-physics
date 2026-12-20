"""Checks for primary_fixed geometry, spin, Born normalization and samples."""
from primary_fixed import *
from abrr_virt import remainder
from primary_sub import p2
from abrr_angles import project
from scipy.special import roots_legendre
from scipy.integrate import quad
import json

def ctrl(u,z):
    def f(t):
        D=1-z*t
        y=(1-t-u)/D
        A=1-t;B=1-y;S=z*t*y
        F=(A*B-u)*(1/A**2+1/B**2)+2*(1+u)*S/(A*B)
        return (t*y)**2/(2*D*u)*F
    return quad(f,0,1-u,epsabs=1e-12,epsrel=1e-12)[0]

def run():
    u=.075
    v=qmc.Sobol(7,seed=9839).random_base2(6)
    p,K,j,a=base(v,u)
    n=rest(p[:,2:3],K,u)[:,0]*2/np.sqrt(u)
    out={}
    def compare(key,x,y,tol=1e-9):
        out[key]=float(np.max(abs(x-y)/np.maximum(1,abs(y))))
        assert out[key]<tol,(key,out[key])
    def check(T):return np.einsum('bi,bij,bj->b',n,T,n)
    for h in [False,True]:
        T=pol4(p,u,h)
        compare('B_or_H_'+str(h),check(T),remainder(p) if h else born(p))
    rho,b,phi=v.T[4:7];x=rho*b/2;y=rho-x;S=a[0]
    r=five(p,a,x,y,phi)
    T=tensor5(r,u,x,y,S)
    compare('P2',check(T),p2(r,S,x,y,u))
    tr=T.trace(axis1=1,axis2=2)/3
    compare('trace',tr,tensor5(r,u,x,y,S,True))
    m=r[:,[0,1,4]]
    M=np.concatenate([m,K[:,None,:]],axis=1)
    for z in [.01,.5,.99]:
        compare('cone_'+str(z),ring(m,K,u,T,z),project(M,z)[2].sum(axis=1))
    t,w=roots_legendre(144);t=(1+t)/2;w=w/2
    zvals=np.array([ring(m,K,u,T,ti) for ti in t])
    compare('cross total',w@zvals,2*K[:,0]*(1-K[:,0])*tr)
    compare('cross z',(t*w)@zvals,(K[:,0]-u)*tr)
    vv=np.stack([t,t,t,t],axis=1)
    data=json.loads((ROOT/'results/primary_fixed.json').read_text())
    for row in data['summary']:
        z=row['z']
        ref=ctrl(u,z)
        compare('born_root_'+str(z),w@pp(vv,u,z)[:,1],ref)
        compare('born_cyl_'+str(z),w@cyl(vv,u,z)[:,1],ref)
        assert abs(row['root_pull'])<4
        if z<4*u/(1+u)**2:assert row['SS']==0
        assert abs(row['sum']-row['SS']-row['PS']-row['PP'])<1.e-11
    for i in [5,7]:
        Y=v[:16].copy()
        Y[:,2]=Y[:,5]=10.**-i
        now=np.stack([pp(Y,u,.5)[:,0],cyl(Y,u,.5)[:,0],mixed(Y,u,[.5])[:,0,0]])
        if i==7:compare('collinear_phi_pair',now,last,.01)
        last=now
    d=json.loads((ROOT/'results/primary_fixed_moment.json').read_text())
    assert np.max(np.abs(d['pull']))<4
    print('maximum scaled error excluding collinear extrapolation',max(list(out.values())[:-1]),out['collinear_phi_pair'])
    (ROOT/'results/primary_fixed_checks.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
