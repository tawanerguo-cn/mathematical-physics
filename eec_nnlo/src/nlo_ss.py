"""Secondary-secondary measured pair in the non-singlet bubble sector.
Returns the CF TF nf coefficient of B and CF (TF nf)^2 coefficient of C.
The default path contains only logs, dilogs and trilogs. See derivations/nlo_ss.md.
"""
import json
from pathlib import Path
from mpmath import mp

TABLE = json.loads((Path(__file__).resolve().parents[1]/"data/nlo_ss_coeffs.json").read_text())


def _S(x):
    # Nielsen S_{1,2} on the real interval -1 <= x < 1.
    if x < 0:
        return _S(-x/(1-x))+mp.log1p(-x)**3/6
    h=mp.log1p(-x)
    return mp.zeta(3)+h*h*mp.log(x)/2+h*mp.polylog(2,1-x)-mp.polylog(3,1-x)


def _basis(z):
    s=mp.sqrt(z)
    l=mp.log(z)
    y=mp.log1p(-z)
    d=mp.polylog(2,z)
    g=mp.polylog(2,s)-mp.polylog(2,-s)
    k0=-y/2
    k1=d-l*k0
    k2=l*l*k0-2*l*d+4*mp.polylog(3,z)+(mp.zeta(2)-d)*y-2*_S(z)
    j0=mp.atanh(s)
    j1=g-l*j0
    j2=l*l*j0-2*l*g+4*(mp.polylog(3,s)-mp.polylog(3,-s)-_S(s)+_S(-s))-2*(mp.zeta(2)-d)*j0
    return (1,y/2-l,l*l-l*y-2*mp.zeta(2)),(j0,j1,j2),(k0,k1,k2)


def _closed(z):
    T,J,K=_basis(z)
    s=mp.sqrt(z)
    def total(name):
        out=0
        for j,row in enumerate(TABLE[name]):
            f,a,b=[mp.polyval(c,z)/(d*z**n) for c,d,n in row[:3]]
            out+=f*T[j]+a*J[j]/s+b*K[j]/z
        return out
    return total('B'),total('C')


def components(z):
    """Return (Bss, Css) on the open interval, in the dz convention."""
    with mp.extradps(12 + (len(z) if isinstance(z,str) else 0)):
        v = mp.mpf(z) if not hasattr(z,"_mpf_") else z
        if not 0<v<1:
            raise ValueError("Expected 0 < z < 1")
        guard = int(mp.ceil(max(-5*mp.log10(v),-mp.log10(1-v))))
        with mp.extradps(guard):
            B,C=_closed(v)
    return +B,+C


def _polynomial(h,z):
    """Ascending powers 1,...,5 in K^3 <G>, and r,L."""
    t=z*(1-h*h)
    r=mp.sqrt(1-t)
    w=h*h/(r*r)
    L=2*mp.log1p(r)-mp.log(t)
    T=(r*r-3)*L+6*r
    U=(r**4-2*r*r+3)*L+2*r**3-6*r
    iso=[4*L/r,-4*L/r,2*(2-r*r)*L/r-4,-t*L/r,t*t*L/(4*r)]
    aniso=[-T/(2*r**3),T/(2*r**3),U/(4*r**3),t*T/(8*r**3),-t*t*T/(32*r**3)]
    return [i+(3*w-1)*a for i,a in zip(iso,aniso)],r,L


def radial(h,z):
    """Separate cross-check via the azimuth-averaged, K-integrated (pre-Hermite) kernel."""
    coef,r,L=_polynomial(h,z)
    b,c=mp.zero,mp.zero
    for n,v in enumerate(coef,2):
        coeff=v*(2/(1+r))**n/n
        b+=coeff
        c-=coeff*(L+mp.mpf(5)/3+mp.mpf(2)/n)
    return b*(1-h*h)/(12*z),c*(1-h*h)/(9*z)


def quadrature(z):
    """One-dimensional integral, for cross-checking the closed form."""
    with mp.extradps(8):
        v=mp.mpf(z)
        if not 0<v<1:
            raise ValueError("Expected 0 < z < 1")
        def pair(h):
            b,c=radial(h,v)
            return mp.mpc(b,c)
        out=mp.quad(pair,[0,mp.mpf('0.5'),1])
    return +out.real,+out.imag
