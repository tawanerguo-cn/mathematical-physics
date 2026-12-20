"""Independent full spin-current quadrature of the rapidity integral."""
import numpy as np, json, time
from scipy.special import roots_legendre
from singlet_fixed import local,boost,sign
from singlet_eik_tree import real,Gs
from v20sing_radial import ROOT,examples
def points(g,t):
    z,P,L=map(float,(g['z'],g['P'],g['L']))
    M=P**.5
    A,B,C,K=np.array(g['directions'],float)
    # Direct four-vectors in the timelike recoil frame. No Wick coefficients.
    x=t*(1-P)
    y=(1-P-x)/(1-z*x)
    def ray(n,x):return np.r_[1.,n]*x/2
    a,b=ray(A,(x-z*x*y)/M),ray(B,(y-z*x*y)/M)
    c,d,k=ray(C,M),ray(-C,M),ray(K,M*(1-L*L))
    rest=np.array([M,0,0,0])
    q=rest+a+b
    def apply(p,r,w):return boost(np.array([p]),np.array([r]),np.array([w]))[0]
    def lab(p):return apply(p,q*sign,1.)
    cp=apply(L*c,rest-k,L*M)
    dp=apply(L*d,rest-k,L*M)
    p=np.array(list(map(lab,[a,b,c,d])))
    f=np.array(list(map(lab,[a,b,cp,dp,k])))
    err=max(np.max(abs(f.sum(axis=0)-np.array([1.,0,0,0]))),np.max(abs(p[:,0][:2]*2-[x,y])))
    assert err<1e-12
    a=real(f)-Gs(p)*local(p[None],f[None,4])[0]
    u=p[[0,2,1,3]]
    b=real(f[[0,2,1,3,4]])-Gs(u)*local(u[None],f[None,4])[0]
    c=real(f[[0,4,2,3,1]])
    return ((1-P)*(x*y)**2/(2*(1-z*x)))*P*(1-L**2)/64*np.array([2*a,4*b,4*c])
def quadrature(g,n):
    x,w=roots_legendre(n)
    v=(1+x)/2
    k=float(g['d'])**.5
    h=k*(1-v)+v
    return ((w*k/(2*h*h))@np.array([points(g,t) for t in v/h]))
def run():
    data=json.loads((ROOT/'results/v20sing_radial.json').read_text(encoding='utf-8'))
    checks=[]
    for (pars,g),row in zip(examples(),data['samples'],strict=True):
        assert row['parameters']==pars
        exact=np.array([float(row['channels'][ch]['value']) for ch in ['same','cross','qg']])
        old=quadrature(g,32);new=quadrature(g,72)
        diff=abs(new-exact)/(1+abs(exact))
        print(pars[0],abs(old-exact).max(),diff.max(),flush=True)
        assert diff.max()<5e-8
        checks.append(dict(parameters=pars,order32=old.tolist(),order72=new.tolist(),analytic=exact.tolist(),
                     scaled_error=diff.tolist()))
    out={'scope':'Direct spin currents in q rest frame, with 32 and 72 point Gauss rules, versus rational residues.',
         'max_scaled_error':max(max(q['scaled_error']) for q in checks),'checks':checks}
    (ROOT/'results/v20sing_radial_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
