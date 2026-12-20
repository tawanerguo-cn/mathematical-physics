"""Checks on the exact Fff columns, the end-point table, and the uniform tail."""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(850)

from collections import defaultdict
import json
from math import comb
from flint import arb, ctx, fmpq as Q
import sympy as s
import v20ffcol as f
from v20hardff import enclose as full_angle
from v20nineflseries import predict


def pp():
    p = f._input('results/ibp_pp.json')
    pieces = defaultdict(int)
    for key, factor in (('Q0', s.Rational(25, 18)), ('Q1', s.Rational(5, 3)), ('Q2', 1)):
        for label, r in p[key].items():
            pieces[label] += s.Rational(8, 9)*factor*s.sympify(r)
            if key == 'Q0':
                pieces['zeta2' if label == '1' else label+'*zeta2'] -= s.Rational(8, 9)*s.sympify(r)
    assert set(pieces) == set(p['C_pp'])
    for label, r in p['C_pp'].items():
        assert s.cancel(pieces[label]-s.sympify(r)) == 0


def endpoints(T):
    L = s.Symbol('L')
    old = f._input('results/nf2_limits.json')['sum']
    for n, key in [(-1, 'z0_LP'), (0, 'z0_NLP')]:
        assert s.expand(sum(u*L**j for j, u in enumerate(T[n]))-s.sympify(old[key])) == 0
    residues = defaultdict(Q)
    for channel, w, j, k, l, _, r in f._terms():
        if r:
            residues[channel, w, j, k, l] += r
    assert {key: r for key, r in residues.items() if key[2] and r} == {
        ('PS', (), 1, 0, 0): Q(-68, 27),
        ('PS', (1,), 1, 0, 0): Q(-32, 9),
        ('PS', (), 2, 0, 0): Q(8, 9)}
    assert [(key, v) for key, v in residues.items() if
            ((isinstance(key[1], tuple) and len(key[1]) >= 3) or key[1] == 'lt**3')] == [
                (('PP', 'lt**3', 0, 0, 0), Q(-4, 9))]


def recurrences(N):
    basis = f._bases(N+5)
    equations = f._equations()
    for n, state in enumerate(f._transport(equations, N+5)):
        for w, seq in basis.items():
            assert state[w] == seq[n], (n, w)
            assert abs(seq[n]) <= (1 if isinstance(w, tuple) else f.MAXIMA[w])
    return dict(equations=len(equations), bases=len(basis), final_index=N+5)


def ball(u):
    return sum(arb(f._q(a))*arb.pi()**i*arb(3).zeta()**j
               for (i, j), a in s.Poly(u, s.pi, s.zeta(3)).as_dict().items())


def angle(z, N, T):
    ref = full_angle(z, 32)
    analytic = f.enclose(z, N, 75, table=T)
    assert ref.overlaps(analytic), (z, ref, analytic)
    with ctx.workdps(75):
        y = arb(f._q(f._radius(z)))
        L = y.log()
        p = arb(0)
        for n in range(N, -2, -1):
            p = p*y+sum(ball(x)*L**j for j, x in enumerate(T[n]))
        p /= y
        bound = sum(arb(f._q(t))*abs(L)**j for j, t in enumerate(f.tail_bound(z, N)))
        assert (p-ref+arb(0, bound)).contains(0)
        return dict(z=z, direct=ref.str(32), finite_sum=p.str(32),
                    absolute_difference=abs(p-ref).str(12),
                    truncation_bound=bound.str(12), overlap=True)


def differences(T, N, end):
    rows = f.difference_majorant(N)
    with ctx.workdps(45):
        for j, (a, b, c) in enumerate(rows):
            assert abs(ball(T[N][j])) < arb(f._q(a))
            assert abs(ball(T[N][j]-T[N-1][j])) < arb(f._q(b))
            for n in range(N+1, end+1):
                u = T[n][j]-2*T[n-1][j]+T[n-2][j]
                assert abs(ball(u)) < arb(f._q(c)), (j, n)


def run():
    N = 320
    ctx.threads = 1
    pp()
    T = f.read()
    assert sorted(T) == list(range(-1, N+1))
    R = f.coefficients(N+8)
    assert all(R[n] == row for n, row in T.items())
    endpoints(T)
    for n, row in T.items():
        assert not s.expand(predict(n)[3]-row[2]), n
    print('coefficient and projection checks complete', flush=True)
    report = dict(scope='Fff, Born dz, open angle, mu=Q', n_min=-1, n_max=N,
                  exact_rows=len(T), exact_log2_matches=len(T), exact_old_rows=[-1, 0],
                  pp_assembly=True, convergence_radii=[1, 1, 1],
                  transport=recurrences(N),
                  second_difference_test={'anchors': [24, N], 'end': N+8})
    for n in report['second_difference_test']['anchors']:
        differences(R, n, N+8)
    report['angles'] = []
    for z in ('0.01', '0.05', '0.1', '0.25', '0.5', '0.75', '0.9', '0.95', '0.99'):
        q = angle(z, N, T)
        report['angles'].append(q)
        print(z, q['absolute_difference'], q['truncation_bound'], flush=True)
    output = f.OUTPUT.with_name('v20ffcol_check.json')
    output.write_text(json.dumps(report, indent=1)+'\n', encoding='utf-8')


if __name__ == '__main__':
    run()

