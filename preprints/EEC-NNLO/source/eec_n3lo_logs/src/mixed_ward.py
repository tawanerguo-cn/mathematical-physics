"""Finite checks of §145. Run python -B src/mixed_ward.py."""
from itertools import product

import mpmath as mp
import sympy as sp


def close(a, b):
    assert abs(a-b) < mp.mpf("1e-28")*max(1, abs(a), abs(b)), (a, b)


def phases():
    count = 0
    for w, m, ea, eb, qa, qb in product(range(3), range(1, 6), *([range(3)]*4)):
        e, q = ea+eb, qa+qb
        degree = e+q
        gamma = 1+w-m-e
        if w == 2:
            phase = (-1)**m * 1j**((degree+m-2+gamma) % 4)
        elif w == 1:
            phase = 1j**((1+degree-m+gamma) % 4)
        else:
            phase = 1j**((degree-m+1-e-m) % 4)
        assert phase == 1j**(1+q)*(-1)**(m+w)
        if gamma <= 0:
            residue_sign = (-1)**(1-gamma)
            assert (phase*residue_sign*1j**((-q) % 4)
                    == 1j*(-1)**(degree+q))
        count += 1
    return count


def gaussian():
    rho, ha, hb = sp.symbols("rho ha hb")
    y = sp.symbols("y0:4")
    metric = (1, -1, -1, -1)
    # eta=(1,1,0,0) is null in these Minkowski coordinates.
    G = sp.exp(-rho*sum(s*t*t for s, t in zip(metric, y))
               -2*(ha+hb)*(y[0]-y[1]))
    box = sum(s*sp.diff(G, t, 2) for s, t in zip(metric, y))/4
    ward = box+rho*(rho*G.diff(rho)+ha*G.diff(ha)+hb*G.diff(hb)+2*G)
    assert sp.expand(ward/G) == 0
    contraction = -G.diff(y[0])-G.diff(y[1])
    for h in (ha, hb):
        assert sp.expand((contraction+rho*G.diff(h))/G) == 0
    twice = -contraction.diff(y[0])-contraction.diff(y[1])
    assert sp.expand((twice-rho**2*G.diff(ha, hb))/G) == 0
    return 4


def moment(p, q, a, b, c=0, d=0, k=0, l=0, h=0, w=2):
    """Scalar moment at t_N=a_A=a_B=T=1, prior to the rho residue.

    Powers a,b are on u_A,u_B, c,d on s_A,s_B, k on rho, l,h on
    h_A,h_B. The sine prefactor is held fixed when a bare energy
    power is inserted before shifting the Mellin line.
    """
    eps = mp.mpf(3)/37
    m = p+q
    L = -1+eps+m+k+l+h-c-d
    G = mp.gamma
    return (G(p)*G(q)*mp.beta(p+a-1, q+b-1)
            *G(l+1)*G(h+1)*G(-L)
            *mp.beta(L+1-p+c, L+1-q+d)
            *G(2+2*L-m+c+d-w-l-h))



def integration_by_parts():
    count = 0
    for m, a, b, c, d in product(range(1, 4), range(2), range(2),
                                  range(2), range(2)):
        p = mp.mpc("0.5", "0.31")
        q = m-p

        def M(da=0, db=0, dc=0, dd=0, k=0, l=0, h=0, w=2):
            return moment(p, q, a+da, b+db, c+dc, d+dd, k, l, h, w)

        # H_A and H_B before the rho residue.
        A = (M(da=1, k=1)+M(da=1, dd=1, k=1)
             + M(da=1, l=1)+M(da=1, h=1)
             + moment(p+1, q, a, b, c, d))
        B = (M(db=1, k=1)+M(db=1, dc=1, k=1)
             + M(db=1, l=1)+M(db=1, h=1)
             + moment(p, q+1, a, b, c, d))
        close(A, c*M(da=1, dc=-1))
        close(B, d*M(db=1, dd=-1))
        # K^2 without using the Euler identity on the left.
        box = (M(dc=1, k=2)+M(dd=1, k=2)+M(dc=1, dd=1, k=2)
               + M(dc=1, k=1, l=1)+M(dc=1, k=1, h=1)
               + M(dd=1, k=1, l=1)+M(dd=1, k=1, h=1)-2*M(k=1))
        close(box, mp.mpf(3)/37*M(k=1))
        # One contact and both contacts.
        close(M(dc=1, k=1)+M(dd=1, k=1), M(w=1))
        close(M(dc=2, k=2)+2*M(dc=1, dd=1, k=2)+M(dd=2, k=2), M(w=0))
        count += 5
    return count


def check():
    with mp.workdps(48):
        return dict(phases=phases(), gaussian=gaussian(),
                    moments=integration_by_parts())


if __name__ == "__main__":
    print(check())

