"""Abelian secondary vertex, two resolved secondary detectors. See derivations/abss.md.
C_F^2 T_F n_f, dz, sigma0, a=alpha_s/(2pi), mu=Q. This is a partial contribution.
"""
import math
import numpy as np
from scipy.special import roots_legendre
from functools import lru_cache

def decay(w,d):
    # A0, R. d=1-w is kept separately to avoid rounding.
    if w<.09:
        D=sum((k*k+15*k+32)*w**(k+1)/((k+3)*(k+4)*(k+5)) for k in range(-1,19))/w
        R=sum(8*(k+1)*w**k/((k+2)*(k+3)*(k+4)) for k in range(19))
        return (D-R)/d,R
    L=math.log(d)
    return ((3-2*w)*(3*w*(2-3*w)+2*(2*w*w-6*w+3)*L)/(2*d*w**5),
            2*(w*(6-5*w)+2*d*(3-w)*L)/w**4)

def radial(gm):
    # gm=gamma-1, computed as a sum of squares
    sy=np.sqrt(gm*(2+gm))
    L=2*np.arcsinh(sy)
    h=1/(1+gm+sy)**2
    i=(8/15)*h*h*((11*h*h+26*h+35)*L+30*(h*h-1))/((1-h)*(1+h))
    an=(2/15)*h*h*((11*h**4-20*h**3-30*h**2+76*h+35)*L+
              18*h**4-72*h**3+72*h*h+72*h-90)/((1-h)**3*(1+h))
    # replace near zero by a convergent Taylor series
    small=sy<.055
    if np.any(small):
        v=sy[small]/(1+gm[small])
        i[small]=np.polynomial.polynomial.polyval(v,_I)
        an[small]=np.polynomial.polynomial.polyval(v,_D)
    return i,an

@lru_cache(None)
def grid(n):
    x,y=roots_legendre(n)
    return (x+1)/2,y/2

def fold(z,n=36):
    """Returns SS at order 3 and an independent SS control at order 2.
    Piecewise product quadrature, not interval enclosures.
    """
    if not 0<z<1:raise ValueError('0<z<1 required')
    b=math.sqrt(1-z);c=math.sqrt(z)
    x,y=grid(n)
    # h=tanh eta, for eta>=0. Reflected cosines cancel O(sqrt(1-w)).
    # use eta directly, h endpoint corresponds to eta=infinity
    def gauss(points):
        return tuple(np.concatenate(ar) for ar in zip(*[(l+(r-l)*x,(r-l)*y)
                     for l,r in zip(points,points[1:]) if r>l]))
    e,ew=gauss(sorted(set([0.,min(1.,c),1.,3.,7.,15.])))
    chm=2*np.sinh(e/2)**2
    ch=1+chm
    sh=np.sinh(e)
    gm0=(chm+b*b/(1+c))/c
    i0,d0=radial(gm0)
    a0=d0*(3*sh**2/(sh**2+b*b)-1)
    contact=ew@(i0-2*a0)*1.5
    check=ew@(i0+a0)/(12*z**3)
    # phi in [0,pi/2], symmetric sign fold. Resolve the closest approach gamma=1.
    p,pw=gauss(sorted(set([0.,min(1.,c),math.pi/2])))
    cp=np.cos(p)
    cm=2*np.sin(p/2)**2
    epart=ew*2
    def at(w,d):
        A,R=decay(w,d)
        sw,sd=math.sqrt(w),math.sqrt(d)
        p0=1.5*(w*A-R)
        m0=1.5*(d*A+R)
        T0=1.5*A
        a=d*p0+w*m0
        total=0.
        for sign in [-1,1]:
            # y measures distance between the observer and the parent on H3
            gm=(chm[:,None]+.5*((b-sd)**2+(c-sw)**2)+b*sd*(cm if sign<0 else (1+cp)))/(c*sw)
            i,D=radial(gm)
            # projection onto local radial and longitudinal directions
            sy2=gm*(gm+2)
            P=(sd*ch[:,None]+sign*b*cp)**2/(w*z*sy2)
            M=(sh[:,None]**2)/(z*sy2)
            # difference has a regular phi-average at w=1 after extracting log d
            spin=(A-T0)+(T0-p0)*P+(T0-m0)*M
            val=(A*(i-i0[:,None])+2*D*spin-(A-a)*a0[:,None])
            total+=epart@(val@pw)/math.pi
        return w*total
    # Split w=z. Quartic clustering at both endpoints and w=z.
    out=0.
    for q,v in zip(*gauss([0.,.5,1.])):
        norm=q**4+(1-q)**4
        ss=q**4/norm
        cc=(1-q)**4/norm
        j=4*(q*(1-q))**3*v/norm**2
        out+=j*(z*at(z*ss,1-z+z*cc)+(1-z)*at(z+(1-z)*ss,(1-z)*cc))
    return (out+contact)/(12*z**3),check
_I = [16/5, 0, -208/15, 64/3, -4496/225, 128/9, -6544/1575, -64/7, 40144/1575, -3328/75, 3412016/51975, -4626368/51975, 15452432/135135, -31860352/225225, 115036976/675675, -135535168/675675, 127115984/546975, -610087424/2297295]
_D = [0, 0, 36/25, -16/3, 3428/315, -160/9, 40652/1575, -2608/75, 36764/825, -17344/315, 44732684/675675, -368176/4725, 8703388/96525, -594208/5775, 20510972/176715, -87605104/675675, 3482980988/24249225, -106737536/675675]
