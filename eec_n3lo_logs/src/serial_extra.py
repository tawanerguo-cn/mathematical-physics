"""Exact shell shifts and real-integral checks for the three collinear attachments in §61c."""

import argparse
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp

from common import RESULTS, digest, save_result


def shell():
    count = 0
    for i in range(1, 10):
        r, f, g = Q(1, 317 + i), Q(i + 1, i), Q(3 * i + 2, 7)
        A, B, J = Q(2 * i + 1, 4 * i + 1), Q(i + 4, 3 * i + 2), Q(i + 2, 2)
        d = J * (f * A + g * B)
        p = 1 - r * (f + g) / J
        total = r**2 * (d - r * f * g)
        star = total / p
        assert star > 0
        for m, s in ((-r**2 * J * f * A, 1 - r * f / J),
                     (-r**2 * J * g * B, 1 - r * g / J),
                     (r**3 * f * g, Q(0))):
            # Use the two light-cone minus components to check each shell separately.
            minus = r * J * Q(i+3,7) + star / J
            v2 = (minus - star/J) / (r * J)
            vf, vc = (v2 - A)/2, (v2+1-B)/2
            def virtuality(t, a, b):
                return ((J + t * r * (a+b)) * (minus+t*r*r*b) -
                         r * (J**2*v2 + 2*t*r*J*(a*vf+b*vc) + r*r*b*b))
            assert virtuality(-1, f, g) == 0
            if s:
                assert virtuality(-1, f if m==-r**2*J*f*A else 0,
                                   0 if m==-r**2*J*f*A else g) == m+s*star
            for n in range(7):
                a1, a0 = (1+2*star)**n/(3+star), Q(1,3)
                lhs = (a1/(m+s*star)-a0/m)/total
                rhs = ((a1-a0)/star-a0*s/m)/((m+s*star)*p)
                assert lhs == rhs
                count += 1
    return count


def sphere(Z,X,d,sign):
    """Direct integral in R^3, with P_0 or P_1. No complex continuation."""
    assert d in (0,1) and sign in (-1,1)
    assert Z > -mp.mpf('1.5') and X > -mp.mpf('1.5') and X+Z+d/2 < -mp.mpf('1.5')
    def angular(r):
        if r < mp.mpf('1e-18'):
            return mp.mpf(2) if not d else -4*X*r/3
        def a(q):
            return ((1+r)**(2*q+2)-(1-r)**(2*q+2))/(2*r*(q+1))
        v=a(X)
        return ((1+r*r)*v-a(X+1))/(2*r) if d else v
    # Direct polar angle integration, then invert the outside of the unit sphere.
    def radial(t, upper):
        r=1-t**8/2 if upper else t**8/2
        if not 0<r<1:
            return mp.mpf(0)
        exponent=2+2*Z+d
        return 4*t**7*angular(r)*(r**exponent + r**(-exponent-2-2*X))
    return sign**d*2/mp.sqrt(mp.pi)*sum(mp.quad(lambda t:radial(t,up),[0,1]) for up in (False,True))


def numerics():
    with mp.workdps(72):
        h=mp.mpf('1.5')
        errors={}
        def check(tag,a,b):
            err=abs(a-b)/max(1,abs(a),abs(b))
            assert err < mp.mpf('1e-28'), (tag,a,b,err)
            errors[tag] = mp.nstr(err,5)
        for i,s in enumerate(['-1.2','-1.25','-1.125']):
            R=mp.mpf(s)
            for a in (0,1):
                value=mp.gammaprod([h-1+a,h+R,1-h-R],[-R,2*h+R+a-1])
                check(f"y{i}a{a}",sphere(mp.mpf(-1),R,a,1),value)
        for i,(s,u) in enumerate([('-1.3','-0.92'),('-1.125','-1.2'),('-1.2','-1.25')]):
            Z=mp.mpf(s)
            X=mp.mpf(u)
            for d in (0,1):
                value=(-1)**d*mp.gammaprod([h+Z+d,h+X,-h-X-Z],[-Z,-X,2*h+X+Z+d])
                check(f"x{i}d{d}",sphere(Z,X,d,-1),value)
        for t in (0,1,4):
            for frac in ('0.375','0.57'):
                b=mp.mpf(frac)+t/2
                A,B=map(mp.mpf,('1.6','0.79'))
                p=1+t
                a=mp.quad(lambda x:x**(b-1)/(A+B*x)**p,[0,1,mp.inf])
                check(f"g{t}_{frac}",a,mp.beta(b,p-b)*A**(b-p)/B**b)
        for j in range(10):
            x=j+mp.mpc('1.1e-25','2.4e-25')
            check(f"ratio{j}",mp.gamma(-x-1)*mp.rgamma(-x),-1/(1+x))
        return errors


def compute():
    count=shell()
    errs=numerics()
    # Archive a tolerance rather than last-digit noise across quadrature backends.
    return dict(shell=count,energy=sum(k.startswith('g') for k in errs),
                first=sum(k.startswith('y') for k in errs),second=sum(k.startswith('x') for k in errs),
                continued=sum(k.startswith('ratio')for k in errs),
                bound="1e-28",precision=72,axes=["lambda1=0","lambda2=0"])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=RESULTS)
    v=compute()
    save_result("serial_extra.json",v,ap.parse_args().out)
    print(v,digest(v))
