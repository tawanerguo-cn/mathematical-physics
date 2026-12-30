"""Seven directed cuts: symbolic Laurent-polynomial and numerical kernel tests."""

import itertools as it
import mpmath as mp
import sympy as s
from common import save_result, RESULTS


def algebra():
    t, d, e = s.symbols("t d e", nonzero=True)
    # t=exp(i*pi*b), d=exp(i*pi*d0), e=exp(i*pi*e0)
    wave = [-(t**2) / e, -(t**2) / d, -d * e / t**2]  # alpha,beta,gamma
    sin = lambda v: v - 1 / v  # common 2i removed
    sectors = {}
    for c, j, k in it.product("LR", repeat=3):
        if c + j + k == "RLL":
            continue
        # Compare W with the left mother, U5 and U6. Two loop integrations
        # are shared between the real on-shell lines and the virtual side.
        diff = [c != j, c != k, c != "L"]  # cut q,r,M
        nc = sum(diff)
        nvirt = 3 - nc
        side = 1 if c == "L" else -1
        phase = (s.I * side) ** nvirt * (s.I * side * t ** (-side)) ** (2 - nc) / s.I
        extra = side * (-d if j == "L" else 1) * (-e if k == "L" else 1)
        # For one real line, a cut q leaves Y distinguished, r leaves X,
        # and a cut M leaves Z. For two lines, re-route the independent
        # momenta to (M,-q) or (M,-r): missing q,r,M selects Y,X,Z.
        if nc == 0:
            trig = sin(t)
        elif nc == 1:
            trig = sin(wave[[1, 0, 2][diff.index(True)]])
        else:
            trig = sin(wave[[1, 0, 2][diff.index(False)]] / t)
        sectors[c + j + k] = s.expand(phase * extra * trig)
    assert len(sectors) == 7 and s.cancel(sum(sectors.values())) == 0
    for D, E in it.product((-1, 1), repeat=2):
        assert s.cancel(sum(x.subs({d: D, e: E}) for x in sectors.values())) == 0
    # Derive the sign rule by expansion with independent formal scalar products.
    t0, u, v, eps, f = s.symbols("t0 u v eps f")
    a1, a2, a3, b1, b2, b3, c1, c2, c3 = s.symbols("a1:4 b1:4 c1:4")
    DX = eps * (2 * t0 * a1 + a2) + 2 * u * a3
    DY = f * (2 * t0 * b1 + b2) + 2 * v * b3
    DZ = -2 * f * u * c1 + 2 * eps * v * c2 - eps * f * c3
    checks = 0
    for j, p in enumerate([DX, DY, DZ]):
        for (I, J, M, N), coef in s.Poly(p, u, v, eps, f).terms():
            assert M == int(j in (0, 2)) - I and N == int(j in (1, 2)) - J
            checks += 1
    assert checks == 7
    # Linear arguments before applying Gamma(x)Gamma(1-x)=pi/sin(pi x).
    h, D, E = s.symbols("h D E")
    B = h - 1
    a, b, c = 2 * h - 1 - E, 2 * h - 1 - D, D + E - 2 * h + 1
    assert s.expand(a + b + c - 3 * B - 1 + B) == 0
    for x, y, z in it.permutations((a, b, c)):
        assert s.expand(x - B + y + z - h) == 0
        assert s.expand(1 - x + B - z - (y - B)) == 0
        assert s.expand(1 + 2 * B - y - z - x) == 0
        assert s.expand((y - B) + (z - B) - (1 - x)) == 0
        assert s.expand(y - B + x - (h - z)) == 0
        assert s.expand(1 - (y - B) - (z - B) - x) == 0
    slopes = [int(s.diff(w, h)) for w in (a, b, c, a - B, b - B, c - B, a + b)]
    assert all(slopes)
    return dict(
        terms={q: str(z) for q, z in sectors.items()},
        sum="0",
        scalar_parameters="formal nonzero phases t,d,e",
        tensor_generators=checks,
        gamma_slopes=slopes,
    )


def numeric():
    mp.mp.dps = 72
    rows = []
    for b, x, y in [("0.17", "0.4", "0.51"), ("0.42", "0.69", "0.56"), ("0.62", "0.72", "0.73")]:
        b, x, y = map(mp.mpf, (b, x, y))
        z = 1 + 2 * b - x - y
        assert min(x, y, z) > b
        h = 1 + b
        g = mp.gamma
        G = g(b) / mp.pi * mp.fprod(g(w) * g(w - b) for w in (x, y, z))
        res = [mp.fprod(g(w) * g(w - b) for w in (x, y, z)) / g(1 - b) / G - mp.sin(mp.pi * b)]
        for a, c, k in it.permutations((x, y, z)):
            B = g(b) * g(a) * g(c) * g(k - b) * mp.beta(a - b, c - b)
            R = g(b) * g(a - b) * g(c) * g(k) * mp.beta(c - b, a)
            res.extend([B / G - mp.sin(mp.pi * k), R / G - mp.sin(mp.pi * (k - b))])
        # Numerically integrate the ratio representation and its finite-interval
        # transform after interchanging the two independent real cut particles.
        X, Y, Z = mp.mpf("0.71"), mp.mpf("1.23"), mp.mpf("2.09")
        RR = X ** (-b) * mp.quad(lambda r: (Y + r * (X + Y + Z) + r * r * X) ** (-h), [0, 1, mp.inf])
        rev = Y ** (-b) * mp.quad(
            lambda r: (1 - r) ** (2 * b) * (Y * r + X * (1 - r) + Z * r * (1 - r)) ** (-h), [0, 1]
        )
        res.append(RR - rev)
        high = max(map(abs, res))
        assert high < mp.mpf("1e-55")
        rows.append(
            dict(
                b=str(b),
                alpha=str(x),
                beta=str(y),
                gamma=str(z),
                max_residual=mp.nstr(high, 6),
                integral=mp.nstr(RR, 30),
            )
        )
    return rows


def calculate(base=RESULTS):
    report = dict(analytic=algebra(), numeric=numeric())
    save_result("cut_check.json", report, base)
    print(report)
    return report


if __name__ == "__main__":
    calculate()
