"""Compare the fixed-angle scalar code with explicit rest-frame spinors."""
from pathlib import Path
import json,sys,unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import singlet_eik_angles as a
import singlet_eik as e
import singlet_eik_tree as tree

def sphere(n,z,v):
    ax=np.array([0,0,1]) if abs(n[2])<.9 else np.array([1,0,0])
    s=np.cross(n,ax)
    s=s/np.linalg.norm(s)
    b=np.cross(n,s)
    return n*(1-2*z)+2*np.sqrt(z*(1-z))*(s*np.cos(2*np.pi*v)+b*np.sin(2*np.pi*v))
def mixture(axes,u,v):
    k=int(4*u)
    d=sphere(axes[k],(4*u-k)**2,v)
    return d,8/sum(2/np.linalg.norm(n-d) for n in axes)

def spinpoint(z,v):
    t,g,h,j,lam,k,l=v
    ymax=(1-t)/(1-z*t)
    y=ymax*(1-g*g)
    M=np.sqrt((1-t)*g*g)
    x=1-lam**2
    S=z*t*y
    U=t-S;W=y-S
    zp=M*M*S/(U*W)
    A=np.array([0.,0.,1.]);B=np.array([2*np.sqrt(zp*(1-zp)),0.,1-2*zp])
    C,w=mixture([A,-A,B,-B],h,j)
    K,u=mixture([A,B,C,-C],k,l)
    pt=np.array([U/M*np.r_[1,A],W/M*np.r_[1,B],M*np.r_[1,C],M*np.r_[1,-C]])/2
    q=pt.sum(axis=0)
    b=q[1:]/np.linalg.norm(q[1:])
    p5=np.vstack([pt,M*x*np.r_[1,K]/2])
    p5[2:4]=lam*e._boost(pt[2:4],(1-x/2)/lam,-x/(2*lam),K)
    pt=e._boost(pt,q[0],-np.linalg.norm(q[1:]),b)
    p5=e._boost(p5,q[0],-np.linalg.norm(q[1:]),b)
    assert np.allclose(2*pt[:2,0],[t,y])
    assert np.allclose(p5.sum(axis=0),e.UNIT)
    def cut(order):
        real=tree.real(p5[order+[4]])
        approx=tree.Gs(pt[order])*e.soft(np.vstack([pt[order],p5[4]]))
        return real-approx
    jac=w*u*(t*y)**2*g*ymax*lam*M*M*x/32
    return jac*np.array([2*cut([0,1,2,3]),4*cut([0,2,1,3]),4*tree.real(p5[[0,4,2,3,1]]),1])

class CrossCheck(unittest.TestCase):
    def test_angle(self):
        lib=a.compiled()
        rel=a.verify(lib)
        rng=np.random.default_rng(74235)
        err=[]
        for z in (.05,.35,.8,.96):
            points=rng.uniform(.08,.92,(6,7))
            ans=np.empty((len(points),4))
            lib.eik_angle(len(points),z,points,ans)
            ref=np.array([spinpoint(z,p) for p in points])
            part=np.max(abs(ans/ref-1),axis=0)
            err.append(part.tolist())
            self.assertLess(max(part),2e-7)
        data={'max_G5_relative_60_points':rel,'columns':['same','cross','qg','jacobian'],
              'z':[.05,.35,.8,.96],'max_relative_6_points_each':err}
        (ROOT/'results/singlet_eik_spinor.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':unittest.main()
