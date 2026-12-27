"""Independent cut-region and phase checks for Section 34 (scalar marked Y)."""

from itertools import product
from fractions import Fraction as Q
from random import Random
from pathlib import Path
import argparse

import mpmath as mp
import sympy as sp

from common import RESULTS, save_result


def edges(arm):
    j = 0 if arm == "N" else 1
    # Vertices 0,1,2 are N,A,B, 3 is S and 4 is W.
    return [(3, i) for i in range(3) if i != j] + [(3, 4), (4, j)]


def direct_phase(arm, sides, b, d, g):
    """Count uncut lines and independent virtual integrations in each component."""
    E = edges(arm)
    groups = [{v} for v in range(5)]
    phase = mp.mpc(1)
    for i, j in E:
        if sides[i] != sides[j]:
            continue
        phase *= mp.j * sides[i]
        union = groups[i] | groups[j]
        for v in union:
            groups[v] = union
    for c in set(map(frozenset, groups)):
        leaves = len(c & {0, 1, 2})
        if not leaves:
            return None
        s = sides[min(c)]
        phase *= (mp.j * s * mp.expjpi(-s * b)) ** (leaves - 1)
    _, a, bside, s, _ = sides
    return phase * a * bside * s * mp.expjpi((a * d + bside * g) / 2)


def cells(arm, n, b, d, g):
    out = {}
    for a, v, s in product([1, -1], repeat=3):
        p = direct_phase(arm, (n, a, v, s, -1), b, d, g)
        if p is not None:
            want = mp.j * n * mp.expjpi(-n * b / 2)
            want *= a * v * mp.expjpi(-((1 + b - d) * a + (1 + b - g) * v + (b - 1) * s) / 2)
            assert abs(p - want) < mp.mpf("1e-60")
            out[a, v, s] = p
    return out


def network_checks(arm, n, expected):
    """Compare the marked momentum source to direct virtual/real elimination."""
    rng = Random(34123 + 10 * n + int(arm == "A"))
    E = edges(arm)
    seen = set()
    checked = 0
    for _ in range(2500):
        s = (n, rng.choice((1, -1)), rng.choice((1, -1)))
        lens = [sp.Rational(rng.randint(1, 31), rng.randint(1, 9)) for i in E]
        L = sp.zeros(5)
        for (i, j), ell in zip(E, lens):
            L[i, i] += 1 / ell
            L[j, j] += 1 / ell
            L[i, j] -= 1 / ell
            L[j, i] -= 1 / ell
        D = L[3:, 3:].inv()
        H = sp.eye(5)[:, :3]
        H[3:, :] = -D * L[3:, :3]
        u = H * sp.Matrix(s)
        if u[3] == 0 or u[4] >= 0:
            continue
        signs = (*s, int(sp.sign(u[3])), -1)
        seen.add(signs[1:4])
        assert signs[1:4] in expected
        L0, cut, R = sp.zeros(5), [], []
        for (i, j), ell in zip(E, lens):
            beta = ell / abs(u[i] * u[j])
            if signs[i] == signs[j]:
                L0[i, i] += 1 / beta
                L0[j, j] += 1 / beta
                L0[i, j] -= 1 / beta
                L0[j, i] -= 1 / beta
            else:
                col = sp.zeros(5, 1)
                col[i], col[j] = signs[i], signs[j]
                cut.append(col)
                R.append(beta)
        G = sp.zeros(5)
        G[3:, 3:] = L0[3:, 3:].inv()
        H0 = sp.eye(5)[:, :3]
        H0[3:, :] = -G[3:, 3:] * L0[3:, :3]
        sig = sp.diag(*s)
        inj = sp.zeros(5, 1)
        inj[4] = -1
        V = H0.T * inj
        if cut:
            A = sp.Matrix.hstack(*cut)
            P = sp.diag(*R) - A.T * G * A
            V += H0.T * A * P.inv() * A.T * G * inj
        assert sig * V == H[4, :].T / abs(u[4])
        checked += 1
        if checked >= 40 and seen == set(expected):
            break
    assert seen == set(expected)
    return checked


def direct_N(phase, n, b, a, c, mu, t):
    # Split at x+y=0 and at S=0; integrate each positive cell by beta integrals.
    B, F = mp.beta, mp.hyp2f1
    r = a + c
    gamma = 1 - mu - r - b

    def weight(sign, ss):
        return (
            B(a, c) * phase.get((sign, sign, ss), 0)
            + B(c, 1 - r) * phase.get((sign, -sign, ss), 0)
            + B(a, 1 - r) * phase.get((-sign, sign, ss), 0)
        )

    if n > 0:
        val = t ** (b + mu) * (1 + t) ** (r - 1) * B(1 + mu, gamma)
        return val * F(1 - r, 1 + mu, 1 + mu + gamma, 1 / (1 + t)) * weight(-1, -1)
    neg = (1 + t) ** mu * B(r, gamma) * F(-mu, r, r + gamma, t / (1 + t))
    low = (1 + t) ** mu * B(r, b) * F(-mu, r, r + b, 1 / (1 + t))
    high = t ** (b + mu) * B(b, 1 + mu) * F(1 - r, b, b + 1 + mu, -t)
    return neg * weight(-1, -1) + low * weight(1, -1) + high * weight(1, 1)


def direct_A(phase, n, b, a, c, mu, t):
    # Use w=x/S. The four intervals end at -1/t, 0, 1, and infinity.
    B, F = mp.beta, mp.hyp2f1
    D = a + b + mu
    gamma = 1 - c - D
    val = [
        t ** (b + mu) * B(b, 1 + mu) * F(D, b, b + 1 + mu, -t),
        t ** (-a) * B(a, 1 + mu) * F(D, a, a + 1 + mu, -1 / t),
        B(a, 1 - D) * F(-mu, a, a + 1 - D, -t),
        t**mu * B(b, 1 - D) * F(-mu, b, 1 - D + b, -1 / t),
    ]
    out = 0
    for v, ss, sw, sz in zip(val, (1, -1, -1, -1), (-1, -1, 1, 1), (1, 1, 1, -1)):
        sa = ss * sw
        if ss * sz == n:
            out += v * (B(D, c) * phase[sa, -n, ss] + B(c, gamma) * phase[sa, n, ss])
        else:
            out += v * B(D, gamma) * phase[sa, -n, ss]
    return out


def combined(arm, n, b, a, c, mu, t):
    gamma = 1 - a - b - c - mu
    power, other = (gamma, a + c) if arm == "N" else (a, c + gamma)
    coef = -mp.j * n * mp.expjpi(-(n * b + 1 + mu + n * gamma) / 2)
    coef *= 2 * mp.pi * mp.gamma(1 + mu) * mp.gamma(gamma)
    coef /= mp.gamma(1 - a) * mp.gamma(1 - b) * mp.gamma(1 - c)
    radial = t ** (-power) * mp.beta(1 - other, 1 - b)
    return coef * radial * mp.hyp2f1(power, 1 - other, 2 - other - b, -1 / t)


def compute():
    checks = []
    with mp.workdps(76):
        for arm, n in product(("N", "A"), (1, -1)):
            parms = (
                (("0.2", "1", "1", "1.3"), ("0.1", "0.98", "1.01", "1.64"))
                if arm == "N"
                else (("0.1", "1", "1.05", "1.825"), ("0.16", "1.02", "1.09", "1.73"))
            )
            err = []
            for row in parms:
                b, d, g, eta = map(mp.mpf, row)
                a, c, mu = 1 + b - d, 1 + b - g, eta - 2
                phase = cells(arm, n, b, d, g)
                fn = direct_N if arm == "N" else direct_A
                for t in map(mp.mpf, ("0.125", "0.8", "1", "3.7", "13")):
                    x = fn(phase, n, b, a, c, mu, t)
                    y = combined(arm, n, b, a, c, mu, t)
                    err.append(abs(x - y) / abs(y))
            assert max(err) < mp.mpf("1e-60")
            checks.append(
                dict(
                    arm=arm,
                    N="L" if n > 0 else "R",
                    cuts=len(phase),
                    colours_ABS=sorted("".join("L" if i > 0 else "R" for i in ss) for ss in phase),
                    fixed_t_checks=len(err),
                    parameters=parms,
                    max_relative_error=mp.nstr(max(err), 8),
                    rational_networks=network_checks(arm, n, phase),
                )
            )
        # Leading coefficients divided by i*pi and evaluated at unit invariants.
        common = Q(-1, 4) * Q(1, 6) * 2
        leading = dict(N=str(common * Q(-1, 5)), A=str(common * Q(1, 4) * Q(1, 5)))
        assert leading == dict(N="1/60", A="-1/240")
        # The N-arm direct three-cut ratio, including the physical continuation.
        residuals = []
        ratios = []
        for b in map(mp.mpf, (".031", ".087", ".12", ".181")):
            f = mp.gamma
            beta = mp.beta
            rhs = (
                2
                * mp.pi
                * f(2 + 2 * b)
                * f(1 + 2 * b)
                * f(1 - 5 * b)
                / f(1 - b) ** 3
                * beta(1 + 3 * b, 1 - b)
                / (-5 * b)
            )
            lhs = mp.tan(mp.pi * b) * f(1 + 2 * b) * beta(b, b) * beta(1 + 3 * b, -5 * b)
            residuals.append(abs(lhs - rhs) / abs(rhs))
            # For N=R the S=L piece is scaleless. Sum the four S=R
            # regions after integrating the split length; use continued beta.
            sigma = cells("N", -1, b, mp.mpf(1), mp.mpf(1))
            same = beta(b, b)
            mix = beta(b, 1 - 2 * b)

            def coeff(s):
                return same * sigma[s, s, -1] + mix * (sigma[s, -s, -1] + sigma[-s, s, -1])

            val = -f(1 + 2 * b) * (coeff(-1) * beta(2 * b, -5 * b) + coeff(1) * beta(2 * b, 1 + 3 * b))
            ratios.append(abs(val / (mp.j * mp.expjpi(-3 * b) * rhs) - 1))
        assert max(residuals) < mp.mpf("1e-60")
        assert max(ratios) < mp.mpf("1e-60")
        return dict(
            tests=checks,
            fixed_t_total=sum(q["fixed_t_checks"] for q in checks),
            phase_weight="sA*sB*sS*exp(i*pi*(sA*d+sB*g)/2)*Phi",
            leading_over_i_pi=leading,
            direct_physical_N=mp.nstr(max(residuals), 8),
            transfer_to_right_N=mp.nstr(max(ratios), 8),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    out = parser.parse_args().out
    report = compute()
    save_result("soft_endpoint.json", report, out)
    print(report)
