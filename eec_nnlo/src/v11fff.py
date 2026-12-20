"""Abelian physical poles by a reduced two-leg decay at fixed recoil."""
from v11residual import *
from v11inclusive import antenna_qq,N,n,F,C,p,u,e
from ibp_vv import hard as finite
def terms():
    h,rv,rr=antenna_qq()
    def ab(x):
        y=s.expand(s.cancel(x.subs(n,0)/(N-1/N))).xreplace({1/N:C-2*F,N:C})*2
        return np.array([float(y.expand().coeff(F).coeff(e,j).subs({p:s.pi**2,u:s.zeta(3)})) for j in range(-4,0)])
    return ab(rr),ab(rv)
def bridge(z,step):
    z=mp.mpf(str(z));v0=mp.mpf(0);v1=mp.mpf(0)
    for i in range(-4*step,4*step+1):
        v=mp.mpf(i)/step
        r=mp.exp(-mp.pi*mp.sinh(v))
        t=1/(1+r);tm=r/(1+r)
        dw=mp.pi*mp.cosh(v)*tm*t/step
        den=tm+(1-z)*t;y=tm/den
        fac=dw*t*t*y*y/(2*den)
        a=(1-z)*t/den;h=z*t*y
        for U,W,k in ((a,h,1),(h,a,2)):
            V=tm
            H0,H1=finite(U,V,W,check=False)[0]
            L=mp.log(W);M=-mp.log(U*V*W)
            B=-8+7*mp.pi**2/6;D=-16+7*mp.pi**2/4+14*mp.zeta(3)/3
            T0=U/V+V/U+2*W/(U*V);T1=-U/V-V/U-2
            d0=B+3*L-L**2;d1=D-B*L-3*L**2/2+L**3/3
            d=H0-d0*T0;dd=H1-d0*T1-d1*T0
            v0+=k*fac*2*d
            v1+=k*fac*((3+2*M-2*L)*d+2*dd)
    return np.array([0.,0.,float(v0),float(v1)])
def full(z):
    mp.dps=45
    m=pts('v11residual')[z]
    V=np.array(pts('ibp_vv')[z]['coeff']['CF**3'],float)
    r,v=terms()
    B=bridge(z,21 if z>.9 else 16)
    y=m['21'];l=y['H2']
    rv=np.convolve(v,l)[:4]+B
    rr=np.convolve(r,l)[:4]
    P=pts('v11power')[z]['one']
    d=np.array([0.,0.,y['auxiliary_check'],P[3]+1.5*y['auxiliary_check']])
    delta=rr+rv+V
    err=np.max(abs(delta)/(1+abs(V)))
    print(z,'rr',rr+d,'rv',rv-d,'delta',delta,err,flush=True)
    return dict(RR=(rr+d).tolist(),RV=(rv-d).tolist(),VV=V.tolist(),auxRR=rr.tolist(),auxRV=rv.tolist(),virtual_difference=B.tolist(),four_body_transfer=d.tolist(),mesh_shift=abs(y['auxiliary'][3]-m['14']['auxiliary'][3]),check=delta.tolist(),scaled=float(err))
if __name__=='__main__':
    from multiprocessing import Pool
    keys=list(pts('v11residual'))
    with Pool(3)as pool:out=dict(zip(keys,pool.map(full,keys)))
    (root/'results/v11fff.json').write_text(json.dumps(dict(note='Born CDR FFF only, open angle. Shared transfer cancels algebraically. No finite term.',powers=list(range(-4,0)),points=out),indent=1)+'\n')
