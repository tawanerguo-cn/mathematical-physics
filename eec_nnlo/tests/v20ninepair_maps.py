"""Energy substitution and legacy integrand checks. Kept separate from all production archives."""
from v20ninepair_base import single
if __name__=='__main__':single()
import numpy as np
from v20ninepair_map import sample,energy,scales,share,qwarp,geometry
from v20ninepair import sample as legacy,sobol,settings,refs,SIDES,TAGS

def run():
    q,w=np.polynomial.legendre.leggauss(160)
    t=(1+q)/2;w=w/2
    err=[]
    for L in (1.,5.,30.,56.):
        for R in (0.,1.,5.,8.):
            v,d=energy(t,L,R)
            assert np.all((v>0)&(v<1)&(d>0))
            for k in (0,1,3,9):
                err.append(abs(w@(v**(k+1)*d/t)-1/(k+1)))
            if not R:np.testing.assert_allclose(v,np.expm1(L*t)/np.expm1(L),rtol=2e-14)
    print('largest energy moment discrepancy',max(err),flush=True)
    assert max(err)<4.e-12
    n=0
    for z in SIDES:
        a,d=share(t,z)
        np.testing.assert_allclose(share(1-t,z)[0],(1-z)*(1-a)/(1-z+z*a),rtol=1e-10,atol=1e-14)
        np.testing.assert_allclose(d/(1-z+z*a),-np.log1p(-z)/z,rtol=1e-13)
        for p in (2.,2.4):
            v,J=qwarp(np.tile(t[:,None],(1,5)),z,p)
            assert np.all(J>0) and abs(w@J-1)<1e-9
            r=v[:,2]**p
            np.testing.assert_allclose(r/(r+(1-v[:,2])**p),
                share(t**p/(t**p+(1-t)**p),z)[0],rtol=2e-13)
        h=refs(z)
        for c,tag in enumerate(TAGS,1):
            u=sobol(8,928417+c+int(1000*z),5)
            mode,a=settings[tag]
            args=(u,z,c,mode,a,c%2,3,.05,np.array(h['B'][c-1]))
            b,x,y=legacy(*args)
            b2,x2,y2=sample(*args,(0.,0.))
            np.testing.assert_allclose(x,x2,rtol=2.e-12,atol=2.e-14)
            # At equal maps the two arithmetically different v substitutions
            # differ by ULPs. Test the full untruncated mean at finite precision.
            gap=abs(b2[:,0]-b[:,0]).mean()/(1+abs(b[:,0]).mean())
            if gap>1.e-5:raise AssertionError((z,c,gap))
            d,x3,y3=sample(*args,scales(z,tag))
            assert np.all(np.isfinite(d)) and np.all(x3[:,-1]>0)
            for bias in (0.,.25,.35):
                g=lambda t:geometry(t,z,a,c%2,scales(z,tag),bias)
                geom,inv=g(u)
                const=geom[:,-1]*inv.prod(1)
                if not bias:base=const
                else:np.testing.assert_allclose(const,base,rtol=3e-14)
                for j in (0,1):
                    step=1e-4*np.minimum(u[:,j+3],1-u[:,j+3])
                    up=u.copy();down=u.copy()
                    up[:,j+3]+=step;down[:,j+3]-=step
                    diff=np.log(g(up)[0][:,8+j]/g(down)[0][:,8+j])/(2*step)
                    np.testing.assert_allclose(diff,1/inv[:,j],rtol=2e-7)
            n+=len(u)
            print(z,c,'zero-shift relative L1',gap,flush=True)
    print('checked',n,'per map',flush=True)
if __name__=='__main__':run()
