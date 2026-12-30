"""Full-colour integer Kronecker matrices for 2H, without sector truncation."""

from fractions import Fraction
from itertools import product

import numpy as np
from scipy import sparse


def index(w, digits):
    z = 0
    for c in w:
        z = z*len(digits) + digits[c]
    return z


def chi(c):
    return int(c == 1) - int(c == 2)


def direct_vector(w, model, scale):
    """Match a coloured basis word by successive adjacent nonflat cancellations."""
    rest = [i for i, c in enumerate(w) if c]
    pairs = []
    while True:
        for k, (i, j) in enumerate(zip(rest, rest[1:])):
            if w[i] > 0 > w[j]:
                if w[i] != -w[j]:
                    return 0, 0, 0
                pairs.append((i, j, (j-i+1)**2))
                del rest[k:k+2]
                break
        else:
            break
    if rest:
        if [w[i] for i in rest] != [-1]*(2 if model == "F" else 1):
            return 0, 0, 0
        a = rest[0] + sum(g for i, j, g in pairs if j < rest[0])
        den = len(w) - len(rest) + sum(g for i, j, g in pairs)
        assert scale % den == 0
        return a*(scale//den), 0, 0
    val = 0
    for i, j, h in pairs:
        if any(p < i and j < q for p, q, g in pairs):
            continue
        a = j-i-1 + sum(g for p, q, g in pairs if i < p and q < j)
        den = len(w) - 2 + sum(g for p, q, g in pairs) - h
        assert scale % den == 0
        val += chi(w[i])*a*(scale//den)
    return 0, val, 1


def local_terms(model, n, s, digits):
    d = len(digits)
    colors = range(1, s+1)
    blocks = {}

    def add(tag, x, y=None, weight=1):
        dim = d**len(x)
        if tag not in blocks:
            blocks[tag] = (len(x), np.zeros((dim, dim), dtype=np.int64))
        m = blocks[tag][1]
        i = index(x, digits)
        m[i, i] += weight
        if y is not None:
            j = index(y, digits)
            m[j, j] += weight
            m[i, j] -= weight
            m[j, i] -= weight

    for a in colors:
        add("left", (-a,), weight=2)
        add("right", (a,), weight=2)
        if model == "M":
            add("u", (a, 0), (0, a))
            add("d", (0, -a), (-a, 0))
            add("pair", (a, -a), (0, 0))
    for a, b in product(colors, repeat=2):
        if a != b:
            add("bad", (a, -b), weight=2)
        if model == "F":
            add("recolour", (a, -a), (b, -b))
            for c in colors:
                add("u", (a, b, -c), (b, -c, a))
                add("d", (b, -c, -a), (-a, b, -c))
    for tag, (width, mat) in blocks.items():
        sites = {"left": [0], "right": [n-1]}.get(tag, range(n-width+1))
        for i in sites:
            left = sparse.eye(d**i, dtype=np.int64)
            right = sparse.eye(d**(n-width-i), dtype=np.int64)
            yield (tag, i), sparse.kron(sparse.kron(left, mat, format="csr"),
                                        right, format="csr")


def lift(w, s, digits, pairing):
    arcs, _ = pairing(w)
    for colors in product(range(1, s+1), repeat=len(arcs)):
        cw = [-1 if c == "d" else 0 for c in w]
        sign = 1
        for (i, j), c in zip(arcs, colors):
            cw[i], cw[j] = c, -c
            if w[i] == "U":
                sign = chi(c)
        if sign:
            yield index(cw, digits), sign


def dot(x, y):
    return sum(int(x[i])*int(y[i]) for i in np.flatnonzero(x))


def compare(model, n, s, graphs, refs, moves, pairing, scale):
    alphabet = list(range(1, s+1)) + list(range(-1, -s-1, -1))
    if model == "M":
        alphabet.append(0)
    digits = {c: i for i, c in enumerate(alphabet)}
    d, dim = len(digits), len(digits)**n
    # Conservative row-sum bound for every matrix-vector multiplication below.
    assert 100*n*n*s**3*scale < 2**62
    raw = np.array([direct_vector(w, model, scale) for w in product(alphabet, repeat=n)],
                   dtype=np.int64)
    trial, ground = raw[:, :2], raw[:, 2]
    reduced = np.zeros_like(trial)
    predicted = {}
    for col, st in enumerate(graphs):
        for w, x in st.items():
            ids, signs = map(np.array, zip(*lift(w, s, digits, pairing)))
            f = x.a*(scale//x.total)
            reduced[ids, col] += signs*f
            for e in moves(model, w):
                key = (e.tag, e.site)
                if key not in predicted:
                    predicted[key] = np.zeros_like(trial)
                y = st[e.other]
                mult = s if e.tag == "pair" and not e.high else 1
                predicted[key][ids, col] += signs*mult*(f - y.a*(scale//y.total))
    assert np.array_equal(trial, reduced)
    shape = (dim, dim)
    h = sparse.csr_matrix(shape, dtype=np.int64)
    count, error = 0, np.zeros(2, dtype=np.int64)
    for key, term in local_terms(model, n, s, digits):
        count += 1
        assert not np.any(term @ ground)
        diff = term @ trial - predicted.pop(key, 0)
        error = np.maximum(error, np.max(np.abs(diff), axis=0))
        h += term
    assert not predicted and not np.any(error)
    ix = np.arange(dim)
    allowed = (np.array(alphabet)[ix//(d**(n-1))] >= 0) & (np.array(alphabet)[ix % d] <= 0)
    hard = h[allowed][:, allowed]
    rows = []
    for col, name in enumerate(("down", "mark")):
        v = trial[:, col]
        overlap, boundary = dot(v, ground), dot(v[~allowed], v[~allowed])
        norm, twice = dot(v, v), dot(v, h @ v)
        mass, eng = refs[col][s]
        factor = 2 if col else 1  # squared norm of (1,-1,0,...)
        assert overlap == boundary == 0
        assert norm == factor*scale**2*mass and twice == 2*factor*scale**2*eng
        assert dot(v[allowed], hard @ v[allowed]) == twice
        q = Fraction(twice, 2*norm)
        rows.append([model, n, s, dim, name, scale, np.count_nonzero(v),
                     count, error[col], overlap, boundary, str(q), float(q)])
    return rows
