"""Section 135. Checks of the branch orientation, angular moments and Mellin line."""

import argparse
from math import comb
from pathlib import Path
import mpmath as mp

from common import RESULTS, save_result


def jump():
    # T(-1) by its three real intervals, including the physical opposite signs.
    A, B, J, R = map(mp.mpf, ("-0.58", "-0.63", "0.55", "0.39"))
    N = A + B + J
    phase = lambda x: mp.exp(mp.j * mp.pi * x)
    first = mp.quad(lambda t: t**(J-1) * (1-t)**A * (1-R*t)**B, [0, 1])
    middle = mp.quad(lambda t: t**(J-1) * (t-1)**A * (1-R*t)**B, [1, 1/R]).real
    tail = mp.quad(lambda t: t**(J-1) * (t-1)**A * (R*t-1)**B, [1/R, mp.inf]).real
    pos = mp.quad(lambda t: t**(J-1)*(t+1)**A*(1+R*t)**B, [0, 1, mp.inf])
    direct = phase(A-B)*first + phase(-B)*middle + tail - phase(N)*pos
    cut = -2*mp.j*mp.sinpi(B)*(phase(A)*first + middle)
    assert abs(direct-cut) < mp.mpf("1e-20")
    return dict(direct=mp.nstr(direct, 18), cut=mp.nstr(cut, 18), absolute_below="1e-20")


def ordered_mother(b):
    # Use unexpanded finite-b time Beta factors before the binomial cancellation.
    tests = []
    for mf, mg in ((1, 0), (0, 2), (2, 1), (3, 2)):
        m = mf + mg
        u, d = mp.mpf("0.37"), mp.mpf("0.63")
        positive = sum(comb(mf, l) * mp.beta(1+l, -b-l) * ((u+d)/u)**(b+l)
                       for l in range(mf+1))
        negative = (-1)**(m+1) * (-1)**m * d**mg * u**(mf-1) * positive / (m+2*b)
        target = (-1)**mf * d**m / (u*m)
        assert abs(b*negative/target - 1) < 100*b
        tests.append(dict(mf=mf, mg=mg, ratio=mp.nstr(b*negative/target, 26)))
    return tests


def mother_g(b):
    # Positive half-line relative to (-2 pi i)/b, including the compact crossing.
    cases = 0
    for a in range(6):
        for n in range(6):
            for p in range(n+1):
                val = ((-1)**(p-1) * mp.exp(-2*mp.pi*mp.j*b)
                       * mp.beta(n+b, 1-n-2*b) * mp.beta(a+b, 1-b-n)
                       * (-mp.expm1(4*mp.pi*mp.j*b)))
                if a == n == 0:
                    val += mp.gamma(1-b)*(-mp.expm1(2*mp.pi*mp.j*b))/b**2
                target = -1 if a == n == 0 else ((-1)**(p-1)*comb(a-1, n-1) if 1 <= n <= a else 0)
                assert abs(b*val/(-2*mp.pi*mp.j)-target) < 1000*b
                cases += 1
    return cases


def barnes():
    # m=3, e=j=n_A=n_B=0, D_i=1. Keep both original Mellin lines.
    vals = []
    for mf in range(4):
        c = mp.mpf("0.5") if not mf else mp.mpf("-0.25")
        def f(t):
            z = c + mp.j*t
            p, q = mf+z, 3-mf-z
            return (mp.gamma(p-1)*mp.gamma(p)*mp.gamma(q-1)*mp.gamma(q)
                    * mp.beta(p, q) * mp.sinpi(z)/mp.pi).real
        val = mp.quad(f, [0, 1, 3, 10, 30])/mp.pi
        target = mp.mpf((-1)**(mf+1))/15
        assert abs(val-target) < mp.mpf("1e-32")
        vals.append(dict(mf=mf, result=mp.nstr(val, 20)))
    return vals


def compute():
    with mp.workdps(68):
        b = mp.mpf("1e-22")
        result = dict(jump=jump(), b=mp.nstr(b), ordered_mother=ordered_mother(b),
                      mother_g_samples=mother_g(b))
    with mp.workdps(42):
        result["barnes"] = barnes()
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    data = compute()
    save_result("m11_split_ww.json", data, ap.parse_args().out)
    print(data)
