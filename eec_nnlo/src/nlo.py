"""Open-angle EEC B(z), normalized to Born, coefficient of (alpha_s/(2*pi))**2.
Dixon et al. arXiv:1801.03219v2. No contact terms. Set mpmath.mp.dps.
"""
from pathlib import Path
import json
from mpmath import mp

TABLE = json.loads((Path(__file__).resolve().parents[1]/"data/nlo_coeffs.json").read_text())["coeffs"]
NAMES = ("Blc", "Bnlc", "BNf")


def _g(z, qq=False, nf_only=False):
    """Real values of EEC_NLO_supplemental.m gRules on (0,1)."""
    y, r = 1-z, mp.sqrt(z)
    l, h = mp.log(z), mp.log1p(-z)
    a = mp.log1p(r) - mp.log1p(-r)
    z2, z3 = mp.zeta(2), mp.zeta(3)
    d = mp.polylog(2,z)
    def tri(x):
        return mp.polylog(3,x)
    t = tri(-z/y)
    g21 = h*h + 2*(d+z2)
    g = dict(g00=mp.one, g11=h, g12=l, g21=g21,
             g22=mp.polylog(2,y)-d,
             g23=-a*l+2*(mp.polylog(2,r)-mp.polylog(2,-r)),
             g24=z2, g31=(h-l)*g21-6*(t-z3))
    if nf_only:
        return g
    s = tri(z)
    g.update(g32=h**3+6*h*d-12*(s+t), g33=h**3-12*s+6*h*(d-z2),
             g34=t-3*l*z2+8*z3,
             g35=a*a*(h-l)-8*(tri(-r/(1-r))+tri(r/(1+r)))+2*t+4*h*z2)
    if qq:
        x = mp.sqrt(z/y)
        b = (1+mp.j*x)/2
        u, k = mp.atan(x), mp.log(x)
        g.update(g25=2*(mp.im(mp.polylog(2,mp.j*x))-u*k),
                 g36=h**3-15*h*z2,
                 g37=h*(h*l+d-15*z2/2),g38=z3,
                 g39=-2*mp.pi**2*mp.re(mp.log(b))+4*mp.re(mp.log(b)**3)
                     +24*u*u*k+3*t-12*(2*mp.re(tri(mp.j*x)+tri(2*x/(mp.j+x))-tri(b))-z3))
    return g


def _parse(z):
    # Preserve decimal strings and existing high-precision values near one.
    with mp.extradps(12 + (len(z) if isinstance(z, str) else 0)):
        v = mp.mpf(z) if not hasattr(z,"_mpf_") else z
        if not 0 < v < 1:
            raise ValueError("open-angle EEC requires 0 < z < 1")
        extra = 16 + max(0, int(mp.ceil(-5*mp.log10(v))), int(mp.ceil(-mp.log10(1-v))))
        return v, extra


def _raw(z, names):
    z, extra = _parse(z)
    with mp.extradps(extra):
        r, w = mp.sqrt(z), mp.sqrt(1-z)
        g = _g(z, 'Bqq' in names, names==('BNf',))
        ans = [2*mp.fsum(g[key]*mp.polyval(poly,z)/(den*r**i*w**j)
                         for key,(poly,den,i,j) in TABLE[name]['exact'].items())
               for name in names]
    return tuple(ans)


def components(z):
    """Color stripped B_FF, B_FA, B_Ff in the dz convention."""
    lc,nlc,nf = _raw(z,NAMES)
    with mp.extradps(12):
        ff = lc-2*nlc
    return +ff, +nlc, +nf


def nf(z):
    """Coefficient of CF TF nf only, for independent secondary-pair checks."""
    return +_raw(z,('BNf',))[0]


def identical(z):
    """Part of B_FA multiplying CF(CA-2CF) in B. Already included in components."""
    return +_raw(z,('Bqq',))[0]


def B(z, Nc=3, nf=5):
    """Open-interval B at mu=Q and TF=1/2."""
    ff,fa,fn = components(z)
    ca = mp.mpf(Nc)
    cf = (ca**2-1)/(2*ca)
    return cf*(cf*ff+ca*fa+mp.mpf(nf)*fn/2)


def endpoint(distance, side, order=0, *, qq=False):
    """Expand in distance=z for side 0 or distance=1-z for side 1.
    Include powers -1..order. Returns standard components unless qq=True.
    """
    if side not in (0,1) or not isinstance(order,int) or not -1<=order<=4-side:
        raise ValueError("side=0 or 1; order in [-1,4-side]")
    with mp.extradps(16):
        x=mp.mpf(distance)
        if not 0 < x < 1:
            raise ValueError("distance must be between zero and one")
        l,Z,T,H = mp.log(x),mp.zeta(2),mp.zeta(3),mp.log(2)
        def comp(name):
            return 2*mp.fsum(x**i*l**j*Z**k*T**m*H**n*p/q
                             for i,j,k,m,n,p,q in TABLE[name][str(side)] if i<=order)
        if qq:
            return comp("Bqq")
        a,b,c = map(comp,NAMES)
        return a-2*b,b,c
