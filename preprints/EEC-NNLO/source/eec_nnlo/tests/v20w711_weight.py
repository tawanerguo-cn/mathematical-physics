"""Check the degree-five argument for the (7,11) cluster, including sources."""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(870)
from itertools import product
from collections import Counter
import json
from pathlib import Path
from flint import ctx
import sympy as s

ROOT = Path(__file__).resolve().parents[1]


def paths_full():
    from v20wglobal import paths, source, cleanup
    from v20wglobal_check import replay
    from v20rfdbl_one import Shifted
    out = []
    for mask, edge, j in product((7, 11), ((1, 2), (2, 3)), (0, 1)):
        model = Shifted((mask, 15), edge, (7,)*j)
        V = (0, 1, 2, 3, 4, 7+edge[0], 7+edge[1])
        axes = tuple(i for i in V if i != 1)
        K = set(model.D)  # Include both leaf factors, even at zero b-slope.
        P = paths(source(K, axes, 1), 6, target=(0, 1, 0))
        assert P and not any(P['score'])
        plan = dict(slots=axes, gauge=1, **P)
        trace = replay(K, V, (0, 1, 2, 3), plan)
        assert len(trace) == 6
        out.append(dict(mask=mask, edge=edge, has_S7=j, plan=plan, trace=trace))
        cleanup()
    return out


def transfer():
    # Check the two orientations with the negative edge on the internal leaf
    # based at detector 1. The other orientations follow by relabeling.
    x, y, r, s0, t, c, e = s.symbols('x y r s t c e')
    R, S, h = r+c, s0+e, 1+t
    Sigma = x+y+R+S
    k = h*Sigma
    # Variables in this block stand for vector coefficients along the
    # detector, internal displacement and external displacement, respectively.
    d, w, v = s.symbols('d w v')
    a = x*(y+R)
    b = x*R
    for f in (0, 1):
        angle = (0, d, d+w, f*d+v)
        energy = (x, y, R, h*S)
        def mass(n):
            return sum(energy[i]*energy[j]*(angle[i]-angle[j])**2
                       for i in range(n) for j in range(i))
        lam, mu = s.symbols('l u')
        expr = mass(4)+t*mass(3)+lam*w**2+mu*v**2
        M = s.hessian(expr, (d, w, v))/2
        # The external energy h*S itself contains t, so check the mass-only
        # slope separately.
        slope = s.Matrix([[a, b, 0], [b, R*(x+y), 0], [0, 0, 0]])
        assert all(not s.expand(z) for z in s.hessian(mass(3), (d, w, v))/2-slope)
        M = M.subs({lam: k*R*c/r, mu: k*S*e/s0})
        X, Y, Z = M[1, 1], M[2, 2], M[1, 2]
        assert not s.cancel(X-h*R**2*(Sigma/r-1))
        assert not s.cancel(Y-h*S**2*(Sigma/s0-1))
        assert not s.cancel(Z+h*R*S)
        A, B, C = M[0, 0], M[0, 1], M[0, 2]
        z0, z1 = x+(1-f)*e, y+c+f*e
        U = h**2*R**2*S**2*Sigma*(z0+z1)/(r*s0)
        assert not s.cancel(X*Y-Z**2-U)
        # Normalize the bottom block before taking a determinant to keep
        # sparse symbolic expressions small.
        T = s.diag(1, 1/R, 1/S)
        H = (T*M*T/h).applyfunc(s.cancel)
        assert not s.cancel(H.det()-Sigma**2*z0*z1/(r*s0))
    return 2


def source_residues():
    A, B, C, Z, X, Y, a, b, t = s.symbols('A B C Z X Y a b t')
    D = A*X-B**2
    E = C*X-B*Z
    R = A*Z**2+C**2*X-2*B*C*Z
    F = s.det(s.Matrix([[A, B, C], [B, X, Z], [C, Z, Y]]))
    U = X*Y-Z**2
    assert not s.expand(F-D*Y+R)
    assert not s.expand(X*R-Z**2*D-E**2)
    Dt, Rt = a*X-2*B*b, a*Z**2-2*b*C*Z
    assert not s.expand(a*F.diff(A)+b*F.diff(B)-(Dt*Y-Rt))
    xroot = B**2/A
    assert not s.cancel((X*R/E**2).subs(X, xroot)-1)
    assert not s.cancel((D*U/E**2).subs(Y, R/D)-1)
    # Infinity-X coefficient on the F residue. h marks the dummy variable
    # in the primitive from 0 to t. Only the linear term of the Gram family
    # enters the leading coefficient in X.
    h = s.symbols('h')
    Ah, Bh = A+a*(h-t), B+b*(h-t)
    Dh = Ah*X-Bh**2
    Rh = Ah*Z**2+C**2*X-2*Bh*C*Z
    assert s.expand(Dh*R-Rh*D).coeff(X, 2) == a*C**2*h-a*C**2*t
    assert s.expand(Dt*R-Rt*D).coeff(X, 2) == a*C**2
    # Evaluate three independent generic affine families. Verify that every
    # final simple residue is of source degree at most m+n. A0,B0 are
    # varied together with a formal source p and two nonconstant slopes.
    p = s.Symbol('p')
    tests = []
    for m, n in product((1, 2), range(4)):
        for A0, B0, a0, b0 in ((1+2*p, 3-p, 2, 3), (3-p, 1+p, 5, -2),
                                (7+3*p, 11-p, 7, 4)):
            At, Bt = A0+a0*t, B0+b0*t
            K = s.integrate(s.expand(h**(m-1)*((A0+a0*h)*X-(B0+b0*h)**2)**n), (h, 0, t))
            def coeff(k):
                return s.expand(K).coeff(X, k)
            top = coeff(n)
            hA = -A0/a0
            hB = -B0/b0
            # At X=B^2/A, the residue is sum over these two families.
            # The k=n A-pole is separate. Other terms have only B-poles.
            residues = [s.expand(top.subs(t, hA))]
            for i in range(n+1):
                if i < n:
                    pole = 2*(n-i)
                    g = coeff(i)*a0*At**(n-i-1)
                    residues.append(s.expand(g.subs(t, hB+t)).coeff(t, pole-1))
                pole = 2*(n-i)+1
                g = coeff(i)*At**(n-i)
                residues.append(s.expand(g.subs(t, hB+t)).coeff(t, pole-1))
            for u in residues:
                assert s.degree(u, p) <= m+n and not s.expand(s.diff(u, p, m+n+1))
            tests.append(dict(m=m, n=n, residues=len(residues)))
    return tests


def weight_table():
    def check(v, j):
        P = s.Poly(s.sympify(v), s.pi, s.zeta(3), s.zeta(5), domain=s.QQ)
        for (a, b, c), coeff in P.as_dict().items():
            assert a % 2 == 0 and a+3*b+5*c <= 5+j
    counts = {}
    for tag in ('v20jetdbl_all', 'v20jetind', 'v20rfdbl_1_total'):
        data = json.loads((ROOT/'results'/(tag+'.json')).read_text(encoding='utf-8'))
        n = 0
        for row in data['values'].values():
            if isinstance(row, list):
                row = dict(zip(data['powers'], row, strict=True))
            for p, u in row.items():
                if int(p) <= 0:
                    check(u, int(p))
                    n += 1
        counts[tag] = n
    return counts


def run():
    ctx.threads = 1
    m = weight_table()
    print(m, flush=True)
    P = paths_full()
    print('full paths', [q['plan']['path'] for q in P], flush=True)
    G = transfer()
    print('transfer checks', G, flush=True)
    V = source_residues()
    signs = Counter(v for p in P for row in p['trace'] for h, v in row[2])
    record = dict(weight_tables=m, full_paths=P, tangent_signs=signs, transfers=G,
                  source_families=V, source_residue_samples=sum(i['residues'] for i in V))
    (ROOT/'results'/'v20w711_weight.json').write_text(json.dumps(record, indent=1)+'\n', encoding='utf-8')
    print('source checks', len(V), record['source_residue_samples'], signs)


if __name__ == '__main__':
    run()
