"""Exact checks of the closed near-loop Ward reduction of section 88."""
import argparse
from math import factorial
from pathlib import Path

import numpy as np
import sympy as sp

from common import RESULTS, digest, save_result


def splitting():
    # Null basis (q,h,q',h'), g^2=1. Each tensor has LOWER indices.
    eye = np.eye(4, dtype=np.int64)
    q, h, qd, hd = eye
    H, V = q+h, qd-hd
    g = eye[[2, 3, 0, 1]]

    def eq(a, b):
        assert np.array_equal(a, b), (a, b)

    def vertex(p, r):
        return (np.einsum("ab,c->abc", g, g@(p-r))
                + np.einsum("bc,a->abc", g, g@(p+2*r))
                - np.einsum("ac,b->abc", g, g@(2*p+r)))

    def insert(k):
        return vertex(k, -k)

    def triple(p):
        return (2*np.einsum("ab,c->abc", g, g@p)
                - np.einsum("bc,a->abc", g, g@p)
                - np.einsum("ac,b->abc", g, g@p))

    def link(A, B, C):
        # Contract two external gluons through a tensor C with one open index.
        return np.einsum("ia,abm,bj->ijm", A@g, C, g@B, optimize=True)

    def kernel(p):
        x = np.einsum("ail,ij,bjr->ablr", insert(q), g, insert(q), optimize=True)
        return np.einsum("ablr,lu,rv,uvm->abm", x, g, g, triple(p), optimize=True)

    S = vertex(H, -q)
    c, val, count = -2, None, 0
    for p in eye:
        J = kernel(p)
        core = (q@g@p)*np.outer(g@q, g@q)
        eq(np.einsum("a,abm->bm", q, J), c*core)
        eq(np.einsum("b,abm->am", q, J), c*core)
        for v in (q, h, V):
            L = np.einsum("a,aij->ij", v, S)
            L_N = np.einsum("a,abk,bc,cij->ijk", v, insert(H), g, S, optimize=True)
            for w in (q, h, V):
                R = np.einsum("a,aij->ij", w, S)
                M = g@L@g@R.T@g
                plain = np.einsum("ij,ijm->m", M, J)
                child_q = np.einsum("ij,iak,ab,bjm->mk", M, insert(q), g, J,
                                    optimize=True)
                child_h = np.einsum("ia,ijm,jb,abk->mk", g, J, g,
                                    link(L, R.T, insert(h)), optimize=True)
                parent = np.einsum("aik,ij,bj,ac,bd,cdm->mk", L_N, g, R, g, g, J,
                                   optimize=True)
                # The two orientations of a closed ghost line give -c each.
                vq, wq = v@g@q, w@g@q
                base = (q@g@p)*vq*wq*(g@q)
                if np.array_equal(p, qd) and np.array_equal(v, V) and np.array_equal(w, V):
                    val = int(plain[2])
                m = int(plain[2]) if base[2] else 0
                eq(plain, m*base)
                eq(child_q, 2*(m-c)*np.outer(base, g@q))
                eq(child_h, 2*(m-c)*np.outer(base, g@h))
                eq(parent, 2*m*np.outer(base, g@H))
                eq(child_q+child_h-2*c*np.outer(base, g@H),
                   parent-4*c*np.outer(base, g@H))
                count += 1
    assert val == -68
    return dict(open_tensor_evaluations=count, longitudinal=c, gluon=val,
                ghost_per_orientation=-c, combined=val-2*c)


def ghost_orientations():
    # Slot order follows each all-incoming gluon vertex. At a ghost vertex
    # evaluate -sign(gluon,antighost,ghost)*p_antighost.
    def coeff(mom, gluon, anti):
        old = [gluon, anti, 3-gluon-anti]
        parity = sum(old[i] > old[j] for i in range(3) for j in range(i+1, 3))
        return (-1)**(parity+1) * mom[anti]

    out = []
    for orientation in range(2):
        # q.v=1, h.v=-1 for a transverse hard current v.
        left = coeff([0, -1, 1], 0, 1+orientation)
        right = coeff([0, 1, -1], 0, 2-orientation)
        d1 = coeff([1, -1, 0], 2, 1-orientation)
        d2 = coeff([-1, 1, 0], 2, orientation)
        # Overall vertex order of the gluon computation drops two minus
        # signs (right-hand splitting and D2), hence their product is +1.
        # Four replaced propagators, and one minus sign for the ghost loop.
        plain = (-1)**4 * (-1) * left*right*d1*d2
        # An insertion on the ghost path replaces one extra gluon denominator.
        k_j = -coeff([1, -1, 0], 2, 1-orientation)
        k_h = -coeff([1, -1, 0], 2, orientation)
        assert (plain, k_j, k_h) == (-1, 1, 1)
        out.append(dict(relative_to_c=plain, child_j=k_j, child_h=k_h))
    return out



def soft_ward():
    # Independent physical contractions. k=-a-b-p is the fourth momentum.
    s, t, x, y, z, w, d = sp.symbols("s t x y z w d")
    u = -s-t
    gram = sp.Matrix([[0, u, s, x, z], [u, 0, t, y, w],
                      [s, t, 0, 0, -z-w], [x, y, 0, 0, d],
                      [z, w, -z-w, d, 0]])
    a, b, p, pol, v = (sp.eye(5)[:, i] for i in range(5))
    k = -a-b-p

    def dot(A, B):
        return (A.T*gram*B)[0]

    def V(A, B, l, m):
        return dot(A, B)*(l-m)+dot(A, l+2*m)*B-dot(B, 2*l+m)*A

    def channel(i, j, l, I, J, L):
        # C_i=f^(i p e) f^(e j l). Contact has exactly the same color.
        cubic = dot(V(I, pol, i, p), V(J, L, j, l))/(2*dot(i, p))
        contact = dot(I, J)*dot(pol, L)-dot(I, L)*dot(pol, J)
        return sp.cancel(cubic), sp.expand(contact)

    A, B, N = (channel(a, b, k, a, b, v), channel(b, a, k, b, a, v),
               channel(k, a, b, v, a, b))
    # C_N=C_B-C_A.
    pairs = [tuple(sp.cancel(A[i]-N[i]) for i in range(2)),
             tuple(sp.cancel(B[i]+N[i]) for i in range(2))]
    for cubic, contact in pairs:
        assert cubic != 0 and sp.cancel(cubic+contact) == 0
    return dict(color_basis=["A", "B"], cubic=[str(x[0]) for x in pairs],
                contact=[str(x[1]) for x in pairs], total=[0, 0])


def moments():
    # Angular half-space moment, followed by the common radial log pole.
    # In a term f^m t^j/j!, the exponential expansion supplies (-1)^j.
    # Validate directly the t moment against a moment of the two nested
    # energy variables F <= f. Both (f-F)^j and F^m are polynomials.
    F, f = sp.symbols("F f")
    total = 0
    for m in range(8):
        for j in range(8):
            coeff = sp.Rational(factorial(m)*factorial(j), factorial(m+j+1))
            actual = sp.integrate(F**m*(f-F)**j, (F, 0, f))
            assert sp.cancel(actual - coeff*f**(m+j+1)) == 0
            total += 1
    B, D, X = sp.symbols("B D X", nonzero=True)
    root = -B/D
    for m in range(12):
        # Coefficient of 1/f at infinity. W_N has a second-order denominator.
        pole_A = sp.residue((1/f)**m/(B+D/f)/f**2, f, 0)
        pole_N = sp.residue((1/f)**(m+1)/(B+D/f)**2/f**2, f, 0)
        assert sp.cancel(pole_A - root**m/D) == 0
        assert sp.cancel(pole_N/(m+1) - root**m/D**2) == 0
        assert sp.cancel(-pole_A/X + root**(m+1)/(D*X*root)) == 0
        assert sp.cancel(pole_N/(m+1) + root**(m+1)/(D*B)) == 0
    return dict(split_moments=total, radial_degrees=12, common_factor="-F*/D")


def mother():
    # The U_N term differs from the leg terms by one denominator with
    # no scale parameter. Taylor-expand g before taking the large-radius pole.
    z, C, L, g = sp.symbols("z C L g", nonzero=True)
    for j in range(12):
        direct = sp.residue(g**j/(C**(j+1)*z**(j+3)*(C+L/z)), z, 0)
        expected = -(-g)**j / L**(j+2)
        assert sp.cancel(direct-expected) == 0
    Q, U, Cq, Ch = sp.symbols("Q U Cq Ch", nonzero=True)
    direct = Cq/Q*Q + Ch/U*U - (Cq+Ch)*(Q+U)/(Q+U)
    assert sp.cancel(direct) == 0
    return dict(parent_shift_degrees=12, combined_current_contraction=0)



def contact():
    # Work directly with both signed covariance entries, retaining xy.
    x, y, p, q, rho = sp.symbols("x y zA zB rho")
    v, w, u, t, h = sp.symbols("vA vB U V T")
    sigma = rho*sp.Matrix([[x*(1+y), -x*y], [-x*y, y*(1+x)]])/2
    Z = sp.diag(p/(rho*x), q/(rho*y))
    mat = sp.eye(2)-2*sigma*Z
    adj = Z*mat.adjugate()
    # v U and w V denote the two linear parts of the positive exponent.
    m1, m2 = -x*(rho*v*u+v*w*h), -y*(rho*w*t+v*w*h)
    m12 = v*w*h/2
    z0 = {x: 0, y: 0}
    det = mat.det().subs(z0)
    assert sp.expand(det-(1-p)*(1-q)) == 0
    exponent = sp.cancel(adj[0, 0]*m1+adj[1, 1]*m2
                         +(adj[0, 1]+adj[1, 0])*m12).subs(z0)/det
    f = v*u+w*t+v*w*h/rho
    target = f-f.subs({v: v/(1-p), w: w/(1-q)})
    assert sp.cancel(exponent-target) == 0
    b = sp.Symbol("b")
    for k in range(1, 9):
        coeff = sp.expand_func(sp.binomial(k-1-b, k))*(-1)**k
        assert sp.cancel(coeff.subs(b, 0)) == 0
    return dict(two_covariances=True, determinant=True,
                simultaneous_rescaling=True, orders_tested=list(range(1, 9)))


def fermion():
    from sympy.physics.matrices import mgamma
    metric = [1, -1, -1, -1]
    gamma = [mgamma(i) for i in range(4)]

    def dot(v, w):
        return sum(metric[i]*v[i]*w[i] for i in range(4))

    def sl(v):
        return sum((metric[i]*gamma[i]*v[i] for i in range(4)), sp.zeros(4))

    n, p = sp.Matrix([1, 0, 0, 1]), sp.Matrix([1, 1, 0, 0])
    u = sp.Symbol("u")
    p = u*p
    assert dot(n, n) == dot(p, p) == 0

    def B(v, mu):
        return 4*dot(v, p)*gamma[mu]-2*sl(v)*p[mu]-2*v[mu]*sl(p)

    def check(v, family, norm):
        result = sum((metric[i]*v[i]*family(i) for i in range(4)), sp.zeros(4))
        assert (result-norm*sl(p)).applyfunc(sp.expand) == sp.zeros(4)

    # q external gluon at the left endpoint, then at the right endpoint.
    check(n, lambda i: sl(n+p)*B(n, i)*sl(p), 2*dot(n, p)*dot(n+p, n+p))
    check(n-p, lambda i: 4*dot(n, p)*sl(n)*gamma[i]*sl(p), 0)
    # Q external gluon, again in both orders.
    check(n+p, lambda i: 4*dot(n, p)*sl(n)*gamma[i]*sl(p), 0)
    check(n, lambda i: sl(n-p)*B(n, i)*sl(p), 2*dot(n, p)*dot(n-p, n-p))
    p = u*n
    for i in range(4):
        assert (B(n, i)*sl(p)).applyfunc(sp.expand) == sp.zeros(4)
    return dict(signed_ward_contractions=4, collinear_matrix_zeros=4)



def adjoint():
    # All-incoming order (Q,-q,-p). A ghost probe in slot i is normalized
    # so that its BRST variation is the positive vector Q, q or p.
    metric = sp.diag(1, -1, -1, -1)
    n = sp.Matrix([1, 0, 0, 1])
    e = sp.Matrix([1, 0, 0, -1])/2
    t = sp.Matrix([0, 1, 0, 0])
    x, delta = sp.symbols("x delta", nonzero=True)
    C = 1+x

    def dot(v, w):
        return sp.expand((v.T*metric*w)[0])

    def pair(v, w, pol):
        # v^nu E(w)_{...nu} acting on one gluon polarization
        return 2*dot(v, w)*pol-v*dot(w, pol)-w*dot(v, pol)

    def probe(i, q, p, j, k):
        Q = q+p
        v, w, z = ((Q, j, k), (j, q, k), (j, k, p))[i]
        V = (dot(v, w)*dot(Q+q, z)+dot(w, z)*dot(p-q, v)
             - dot(v, z)*dot(q+2*p, w))
        a, b, c = (dot(r, j)*dot(r, k) for r in (Q, q, p))
        ghosts = (c-b, c-a, a-b)[i]
        defect = (dot(p, p)-dot(q, q), -dot(Q, Q), dot(Q, Q)-dot(q, q))[i]
        assert sp.cancel(V+ghosts-defect*dot(j, k)) == 0
        return sp.cancel(V+ghosts)

    q = n
    p = x*n+delta*t+delta**2*e/(2*x)
    a = delta**2/x
    qr = n-a*e/(2*C)
    Qr = qr+p
    assert sp.cancel(dot(q+p, q+p)-a) == 0
    assert sp.cancel(dot(Qr, Qr)) == 0 and sp.cancel(dot(qr, qr)+a/C) == 0
    probes = [
        probe(1, q, p, e/C, pair(q, p, e/x)),
        probe(2, q, p, e/C, pair(p, q, e)),
        C*probe(0, qr, p, e, pair(Qr, p, e/x)),
        C*probe(2, qr, p, pair(p, Qr, e/C), e),
    ]
    wanted = [2/C, -2*x/C, -2*C, -2*x]
    assert all(sp.cancel(res/a).subs(delta, 0).cancel() == val.expand().cancel()
               for res, val in zip(probes, wanted))
    return dict(probes=["L_q", "L_p", "R_Q", "R_p"], coefficients=[
        "2/(1+x)", "-2*x/(1+x)", "-2*(1+x)", "-2*x"])


def longitudinal_color():
    # Hermitian traceless SU(3) basis: the first seven Gell-Mann matrices
    # and diag(1,1,-2). A repeated index contracts with weight w_i/12.
    basis = []
    for i in range(3):
        for j in range(i):
            a = sp.zeros(3)
            a[i, j] = a[j, i] = 1
            basis.append(a.copy())
            a[i, j], a[j, i] = sp.I, -sp.I
            basis.append(a.copy())
    basis.extend((sp.diag(1, -1, 0), sp.diag(1, 1, -2)))
    weights = [3]*7+[1]
    pairs = {(i, j): a*b for i, a in enumerate(basis) for j, b in enumerate(basis)}
    f = {}
    for (i, j), a in pairs.items():
        for k, b in enumerate(basis):
            val = 4*sp.im(sp.trace(a*b))
            assert val.is_Integer
            if val:
                f[i, j, k] = int(val)

    def channels():
        out = [{}, {}]
        for (i, p, e), x in f.items():
            for (u, j, k), y in f.items():
                if e != u:
                    continue
                for c, key in enumerate(((i, p, j, k), (j, p, i, k))):
                    out[c][key] = out[c].get(key, 0) + x*y*weights[e]
        return out

    import functools

    @functools.lru_cache(None)
    def ordered_trace(R, a, H, b):
        return sp.trace(pairs[R, a]*pairs[H, b])

    def combine(left, soft):
        total = sp.S.Zero
        for (Q, H, h, k), cx in left.items():
            for (a, p, b, kk), cy in soft.items():
                if k != kk:
                    continue
                for q in range(8):
                    if (Q, q, p) not in f:
                        continue
                    for R in range(8):
                        if (q, h, R) not in f:
                            continue
                        weight = 1
                        for i in (Q, H, h, k, a, p, b, q, R):
                            weight *= weights[i]
                        tr = ordered_trace(R, a, H, b)
                        total -= cx*cy*f[Q, q, p]*f[q, h, R]*weight*tr
        return sp.expand(total/12**11)

    C = channels()
    out = [[combine(x, y) for y in C] for x in C]
    assert out == [[-18, -18], [-sp.Rational(27, 2)]*2]
    return [[str(v) for v in row] for row in out]


def longitudinal_ward():
    # Four gluons a,b,k,p. Give p a transverse polarization P.
    # At fixed color, opening any of the other three yields the same scalar.
    s, t, x, y, z, w, d = sp.symbols("s t x y z w d")
    u = -s-t
    a, b, k, p, P, V = (sp.eye(6)[:, i] for i in range(6))

    def calc(which, source):
        norms = dict(A=[1,z,w], B=[z,1,w], K=[z,w,1], P=[z,w,-1-z-w])
        r0, r1, r2 = norms[which]
        gram = sp.Matrix([[0, u, t, s, x, r0], [u, 0, s, t, y, r1],
                          [t, s, 0, u, -x-y, r2],
                          [s,t,u,0,0,-r0-r1-r2], [x,y,-x-y,0,0,d],
                          [r0,r1,r2,-r0-r1-r2,d,0]])

        def dot(i, j):
            return (i.T*gram*j)[0]

        def vert(I,J,i,j):
            return dot(I,J)*(i-j)+dot(I,i+2*j)*J-dot(J,2*i+j)*I

        def channel(i,j,l,I,J,L):
            direct = dot(vert(I,source,i,p),vert(J,L,j,l))/(2*dot(i,p))
            contact = dot(I,J)*dot(source,L)-dot(I,L)*dot(source,J)
            return sp.cancel(direct+contact)

        A, B, K = dict(A=(V,b,k),B=(a,V,k),K=(a,b,V),P=(a,b,k))[which]
        fA = channel(a,b,k,A,B,K)
        fB = channel(b,a,k,B,A,K)
        fN = channel(k,a,b,K,A,B)
        return [sp.cancel(fA-fN), sp.cancel(fB+fN)]

    for i in ("A","B","K"):
        assert calc(i,P) == [-y/2, -x/2]
        assert calc(i,p) == [-t/2, -s/2]
    assert calc("P",V) == [-t/2,-s/2]
    return dict(transverse_reciprocity=3, longitudinal_reciprocity=4)


def longitudinal_endpoint():
    u, v, T, E = sp.symbols("u v T E")
    P = (T+u*E)**2 + (T+(1-u)*E)**2
    integrand = P/(u*(1-u))**4
    out = 40*T**2+40*E*T+8*E**2
    assert sp.expand(sp.residue(integrand, u, 0)-out) == 0
    assert sp.expand(sp.residue(integrand.subs(u, 1-u), u, 0)-out) == 0
    assert sp.integrate(v**2*(1-v)**2, (v, 0, 1)) == sp.Rational(1,30)
    return dict(each_endpoint="40*T**2 + 40*E*T + 8*E**2", ratio="1/30")


def current_spin():
    # An exact trace in independent invariants: two polarization sums are
    # represented by pairing repeated dummy vectors in ordinary gamma traces.
    import functools
    s, t, T = sp.symbols('s t T')
    dot = {("A","B"): T/2, ("B","H"): t/2, ("A","H"): s/2}

    def contracted(pairs):
        # X and Y each occur twice. At both labels join their incident edges.
        edges, result = list(pairs), sp.S.One
        for label in "XY":
            inc = [p for p in edges if label in p]
            edges = [p for p in edges if label not in p]
            if len(inc) == 1:
                assert inc[0] == (label, label)
                result *= 4
            else:
                edges.append(tuple(i for p in inc for i in p if i != label))
        for pair in edges:
            result *= dot.get(tuple(sorted(pair)), 0)
        return result

    @functools.lru_cache(None)
    def pairings(word):
        if not word:
            return ((1, ()),)
        return tuple(((-1)**(j+1)*sgn, ((word[0], word[j]),)+rest)
                     for j in range(1, len(word))
                     for sgn, rest in pairings(word[1:j]+word[j+1:]))

    def trace(word):
        return 4*sum(sgn*contracted(pairs) for sgn, pairs in pairings(word))

    terms = [(1/s,"XAY"), (1/s,"XHY"), (-1/t,"YBX"), (-1/t,"YHX")]
    value = sum(c*d*trace("A"+L+"B"+R[::-1]) for c, L in terms for d, R in terms)
    target = 8*((s+T)**2+(t+T)**2)/(s*t)
    assert sp.cancel(value-target) == 0
    return dict(trace="8*((s+T)**2+(t+T)**2)/(s*t)")


def compute():
    return dict(splitting=splitting(), ghosts=ghost_orientations(), soft_ward=soft_ward(),
                moments=moments(), mother=mother(), contact=contact(), fermion=fermion(),
                adjoint=adjoint(), longitudinal_color=longitudinal_color(),
                longitudinal_ward=longitudinal_ward(), endpoint=longitudinal_endpoint(),
                current_spin=current_spin())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    output = compute()
    save_result("near_ward.json", output, args.out)
    print(digest(output))

