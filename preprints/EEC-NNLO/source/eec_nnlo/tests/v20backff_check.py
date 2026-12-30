"""Exact source, LP, radius and independent ball checks for Fff at y=0."""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(910)
import json
from math import comb
from flint import ctx, arb
import sympy as s
import v20backff as b
import v20ffcol as a
from v20hardff import enclose as full_angle


def exact(T):
    old = json.loads(b.OUT.with_name('v20closed.json').read_text(encoding='utf-8'))
    lp = tuple(map(s.sympify, old['colors']['Fff']['distribution']['back']))
    assert lp == T[-1]+(0, 0)
    basis = b.columns()
    assert len(basis) == 39
    data = a._input('results/v20backff_basis.json')
    for row in data['rows']:
        w = row['basis']
        if isinstance(w, list):
            w = tuple(w)
        key = w, row['log_y'], row['zeta2'], row['zeta3']
        assert tuple(map(str, basis[key])) == tuple(row['polynomial_ascending_y'])
    assert len(data['rows']) == len(basis)
    remaining, original, cancelled = b._ps()
    assert (len(remaining), original, cancelled) == (35, 57, 22)
    # Values of the common-numerator polynomials at y=1.
    assert {key: a._sym(sum(p)) for key, p in basis.items() if key[1] and sum(p)} == {
        ((1, 1), 1, 0, 0): s.Rational(1108, 45),
        ((1,), 1, 0, 0): -s.Rational(4933, 225),
        ((0, 1), 1, 0, 0): s.Rational(44, 45),
        ((), 1, 0, 0): -s.Rational(10813, 4050),
        ((1,), 2, 0, 0): s.Rational(356, 45),
        ((), 2, 0, 0): -s.Rational(824, 135),
        ((), 3, 0, 0): s.Rational(4, 3)}
    # The cubic column is rational. Check every entry directly by binomial expansion.
    p = basis[(), 3, 0, 0]
    B = b.majorant()
    with ctx.workdps(40):
        for n, row in T.items():
            assert row[3] == a._sym(sum(x*comb(n+5-i, 4) for i, x in enumerate(p) if i <= n+1))
            for j, c in enumerate(row):
                bound = sum(v*comb(n+1+r, r) for r, v in enumerate(B[j]))
                assert abs(c).evalf(30) < bound


def uniform_bound(N, bound):
    # t^(N+1) |log t|^j is increasing up to t=1/2 for j<=3 and N>=6.
    # log(2)<7/10. The remaining rational factors have nonnegative series.
    assert N >= 6
    return sum(v*s.Rational(7, 10)**j for j, v in enumerate(bound('0.5', N)))


def sample(z, T, S, N):
    t = s.Rational(z)
    y = 1-t
    raw = b.sum_ball(y, N, 120, T, False)
    certified = b.sum_ball(y, N, 120, T)
    other = a.enclose(t, N, 120, table=S)
    direct = full_angle(z, 45)
    assert all(x.overlaps(y) for x, y in
               ((certified, direct), (certified, other), (direct, other)))
    with ctx.workdps(120):
        M = arb(a._q(y)).log()
        err = sum(arb(a._q(q))*abs(M)**j for j, q in enumerate(b.tail_bound(y, N)))
        return dict(z=z, y=str(y), direct=direct.str(42), finite_sum=raw.str(42),
                    absolute_difference=abs(raw-direct).str(12),
                    tail_bound=err.str(12), overlap_three_ways=True)


def run():
    ctx.threads = 1
    N = 320
    T, S = b.read(), a.read()
    assert sorted(T) == list(range(-1, N+1))
    exact(T)
    R = b.coefficients(N+5)
    assert all(T[n] == R[n] for n in T)
    p, q = uniform_bound(N, a.tail_bound), uniform_bound(N, b.tail_bound)
    assert (p, q) == b.open_interval_bound(N)
    assert p < s.Rational(9, 10**95) and q < s.Rational(31, 10**85)
    data = dict(N=N, exact_rows=len(T), all_v20closed_back_coefficients=True,
                cubic_formula_matches=len(T), half_power_C_groups_cancelled=22,
                through_N_plus_five_consistent=True, all_radii_one=True,
                partition='small for z<=1/2, back for z>1/2',
                uniform_bound_small=str(p.evalf(16)), uniform_bound_back=str(q.evalf(16)),
                uniform_bound_open_interval='3.1e-84', angles=[])
    print('Uniform upper estimates', p.evalf(12), q.evalf(12), flush=True)
    for z in ('0.1', '0.25', '0.5', '0.75', '0.9', '0.95', '0.99', '0.999999'):
        value = sample(z, T, S, N)
        data['angles'].append(value)
        print(z, value['absolute_difference'], value['tail_bound'], flush=True)
    b.OUT.with_name('v20backff_check.json').write_text(json.dumps(data, indent=1)+'\n', encoding='utf-8')


if __name__ == '__main__':
    run()
