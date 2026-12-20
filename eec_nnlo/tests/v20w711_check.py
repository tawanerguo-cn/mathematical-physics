"""Checks of the rational reduction, all independent GG masters and 6-axis paths."""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(870)
import v20w711 as w
from flint import ctx, fmpq as Q
from itertools import product
from hashlib import sha256
from collections import Counter
import json
import sympy as s


def forest():
    from v20wglobal import paths, source, cleanup
    from v20wglobal_check import replay
    from v20rfdbl_one import Shifted
    from v20jetsch import fkey, pp
    out = []
    for mask, edge, j in product((7, 11), ((1, 2), (2, 3)), (0, 1)):
        model = Shifted((mask, 15), edge, (7,)*j)
        drop = {fkey(model.z[2])}
        if j:
            drop.add(fkey(model.z[3]))
        assert all(not model.D[h].rank() for h in drop)
        K = {p for p in model.D if p not in drop}
        V = (0, 1, 2, 3, 4, 7+edge[0], 7+edge[1])
        for g in (1, 2, 3, 0):
            axes = tuple(i for i in V if i != g)
            F = source(K, axes, g)
            P = paths(F, 6, target=(0, 1, 0))
            if P:
                break
            cleanup()
        assert P and not any(P['score'])
        plan = dict(slots=axes, gauge=g, **P)
        trace = replay(K, V, (0, 1, 2, 3), plan)
        assert len(trace) == 6
        out.append(dict(mask=mask, edge=edge, has_S7=j, removed=sorted(str(pp(k)) for k in drop),
                        plan=plan, trace=trace))
        cleanup()
    return out


def controls():
    from v20jetind_exact import decode
    basis = w.log_forms()
    arch = json.loads(w.OUT.read_text(encoding='utf-8'))
    assert len(arch['rows']) == len(basis) == 81
    cases = [(-2, 0, 0, 0, -1, 0, 0, -1, 0),
             (0, 1, 0, 0, -1, 0, 0, -1, -3),
             (1, 0, 0, -1, -1, 0, -1, -1, -1)]
    input_forms = [{(0, 3, v): Q(1)} for v in basis]
    test = []
    for v in cases:
        output = w.descend(v)
        input_forms.extend([{(0, 3, v): Q(1)}, output])
        test.append(dict(input=v, terms=len(output)))
    # Adding a hidden 1/(x+y) in projective variables violates the hypothesis.
    extra = (2, 2, 0, 0, -1, 0, 0, -1, -5)
    assert sum(extra) == -3
    input_forms.append({(0, 3, extra): Q(1)})
    values = w.evaluate(input_forms)
    for v, row, t in zip(basis, arch['rows'], values):
        w.verify_mzv(t)
        assert row['den'] == [w.NAMES[i] for i, n in enumerate(v) if n]
        assert list(map(lambda x: str(decode(x)), t)) == row['normalized']
    for i in range(len(cases)):
        j = len(basis)+2*i
        assert values[j] == values[j+1]
        w.verify_mzv(values[j])
    outsider = decode(values[-1][4])
    assert outsider.coeff(s.polylog(4, s.S.Half)) == 1
    return dict(basis=len(basis), exact_projective_examples=test,
                outside_family=dict(input=extra, normalized_weight4=str(outsider)))


def regularity():
    x, y, r, u, h, j, b, p, q = s.symbols('x y r s u c b f q')
    # Angular Hessian in the single-triple branch: two independent diagonals.
    for a in (0, 1):
        X = r*(x+y+u)+p+(1-a)*r*(x+y)*h
        Y = u*(x+y+r)+q+a*u*(x+y)*h
        U = X*Y-(r*u)**2
        assert s.expand(U.diff(h)-(x+y)*((1-a)*r*U.diff(p)+a*u*U.diff(q))) == 0
    # Pole cancellation in the PG and GP connection vector.
    X, Y = s.symbols('X Y')
    for m in (r, u):
        A = x+y+m
        assert not s.cancel(X/x-Y/m-Y/y-X/A-(y+m)*(X/(x*A)-Y/(y*m)))
    # Partial fraction pivot uses only ordinary hyperplanes.
    accepted = Counter()
    from itertools import combinations
    for size in range(1, 10):
        for ids in combinations(range(9), size):
            pivot, data = w._choice(ids)
            if pivot is None:
                assert set(ids) <= set(data) and w._basis(data).det()
                accepted['independent'] += 1
            else:
                assert pivot in ids and pivot not in w.PROTECTED
                v = sum((w.L.row(i)*s.Rational(str(c)) for i, c in data), s.zeros(1, 4))
                assert v == w.L.row(pivot)
                accepted['dependent'] += 1
    assert sum(accepted.values()) == 511
    return dict(accepted)


def upstream():
    from v20rfdbl_allN import raw_support, sectors, cauchy
    initial = raw_support()
    assert len(initial) == 17 and sum(t['count'] for t in initial) == 48843
    assert len(sectors()) == 86
    C = cauchy()
    assert len(C['rays']) == 12 and all(not row['signed'] for row in C['path'])
    def check(v, j, count):
        A = s.Poly(s.cancel(s.sympify(v)), s.pi, s.zeta(3), s.zeta(5), domain=s.QQ)
        for (a, b, c), n in A.as_dict().items():
            assert not a % 2 and a+3*b+5*c <= count+j, (v, j, count)
    records = {}
    for label in ('v20jetdbl_terminal', 'v20rfdbl_1_parallel', 'v20rfdbl_1_sumtop',
                  'v20jetdbl_all', 'v20jetind'):
        path = w.OUT.with_name(label+'.json')
        D = json.loads(path.read_text(encoding='utf-8'))
        records[label] = sha256(path.read_bytes()).hexdigest()
        if 'values' in D:
            for values in D['values'].values():
                for j, v in zip(D['powers'], values, strict=True):
                    if j <= 0:
                        check(v, j, 5 if label == 'v20jetind' else 6)
        else:
            assert not D['failed_endpoint_checks']
            rows = D.get('b') or dict(zip(D['powers'], D['real'], strict=True))
            for j, v in rows.items():
                if int(j) <= 0:
                    check(v, int(j), 4)
    return dict(raw_groups=len(initial), raw_rows=sum(r['count'] for r in initial),
                sectors=len(sectors()), cauchy_rays=len(C['rays']), sources=records)


def run():
    ctx.threads = 1
    info = dict(upstream=upstream(), circuits=regularity())
    print('upstream and circuit checks', info['circuits'], flush=True)
    info['paths'] = forest()
    print('six-axis paths', [p['plan']['path'] for p in info['paths']], flush=True)
    info['independent'] = controls()
    info['form_digest'] = sha256(w.OUT.read_bytes()).hexdigest()
    w.OUT.with_name('v20w711_check.json').write_text(json.dumps(info, indent=1)+'\n', encoding='utf-8')
    print('verified', info['independent']['basis'], 'independent masters')


if __name__ == '__main__':
    run()

