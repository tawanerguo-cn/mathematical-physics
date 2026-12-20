"""Circular principal-value integral of the displaced collinear harmonic.

Check the discontinuous disk formula directly by a contour integral, then
integrate the finite soft-energy coefficient at fixed and full azimuth.
"""
import numpy as np,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def disk(R,d,angles):
    # H = -partial_x Re(1/z), including the inner circular boundary
    # when zero belongs to the displaced disk.
    t=2*np.pi*(np.arange(angles)+.5)/angles
    b=np.real(1/(R*np.exp(1j*t)+d))*np.cos(t)
    return -2*np.pi*R*b.mean()+np.pi*(abs(d)<R)
def run():
    points=[];err=0
    for r in (.25,.75,1.25,2.,5.):
        for angle in (0.,.23,.97,1.7):
            d=r*np.exp(1j*angle)
            z=disk(1.,d,512)
            want=0. if r<1 else math.pi*np.real(d**-2)
            err=max(err,abs(z-want))
            points.append([r,angle,z,want])
    assert err<5.e-14
    q,w=np.polynomial.legendre.leggauss(32)
    test=[]
    for R in (.1,.01,.001,1.e-5):
        # lambda |d| = exp(v)*R. Avoid the jump by starting at v=0.
        L=math.log(1/R)
        fixed=-np.pi*L/2*np.dot(w,np.exp(-L*(q+1)))
        expected=-.5*np.pi*(1-R**2)
        assert abs(fixed-expected)<2.e-14
        az=fixed*np.mean(np.cos(4*np.pi*np.arange(64)/64))
        assert abs(az)<1.e-15
        test.append([R,fixed,expected,az])
    obj=dict(disk_columns=['shift_over_radius','azimuth','contour','exact'],
             disk_max_error=err,points=points,
             energy_columns=['R_over_lambda0d','fixed_azimuth','exact','full_azimuth'],energy=test)
    (ROOT/'results/v7a_disk.json').write_text(json.dumps(obj,indent=1)+'\n')
    print(err,test[-1])
if __name__=='__main__':run()
