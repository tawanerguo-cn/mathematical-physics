"""Order-six two-mark Y geometries missing from the seven-position extensions."""
import os
for _cap in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_cap] = "1"

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

from common import RESULTS, read_result, save_result, digest, freeze
import double_routes as dr
import double_compare as dc
import tree_routes as tr
import witness5 as w5
from tree_routes import L, R, J, H, A, B, HARD, N, parent


def opposite(s):
    return L if s == R else R


STYLES = ("R", "C1", "C2", "F1", "F2", "B1", "B2")
SITES = ("D+", "D-", "WN", "WA")


def graph(style, site, place, left, right):
    """Orient by the parent n on the left. P belongs to j, Q to k, W to the remote side."""
    fixed = {"n": L}
    edges = {}

    def add(x, y, d):
        assert x != y and (x, y) not in edges and (y, x) not in edges
        edges[x, y] = d

    def end(t, code):
        return t + str(parent(left if t == L else right, code, HARD))

    for side, core in ((L, left), (R, right)):
        for mask in (*core, HARD):
            fixed[side + str(mask)] = side
        for mask in core:
            a, b = end(side, mask), side + str(mask)
            if side == L and mask == N and place == "N":
                add(a, "n", 1)
                add("n", b, 1)
            else:
                add(a, b, int(mask == N))
    typ = style[0]
    jr = {"R": "P", "C": "P", "F": "PZ", "B": "ZP"}[typ]
    chains = [{"D+": "Wa", "D-": "aW"}.get(site, "a"), "b",
              ("n" if place == "j" else "") + jr,
              ("n" if place == "k" else "") + "Q"]
    paths = []
    for leaf, seq in zip((A, B, J, H), chains):
        v = [end(L, leaf), *seq, end(R, leaf)]
        path = list(zip(v, v[1:]))
        paths.append(path)
        for a, b in path:
            add(a, b, 2 if {a, b} & {"P", "Q", "Z"} else 1)
    soft = []
    for seq in ("nWS" if site == "WN" else "nS", "SWa" if site == "WA" else "Sa", "Sb"):
        for a, b in zip(seq, seq[1:]):
            soft.append((a, b))
            add(a, b, 2)
    if typ == "R":
        add("W", "Z", 3)
        marks = [("P", "Z"), ("Q", "Z")]
    elif typ == "C":
        add("P", "Z", 3)
        marks = [("Z", "W"), ("Z", "Q")]
    else:
        marks = [("P", "W"), ("Z", "Q")]
    if style.endswith("2"):
        marks.reverse()
    roots = (L + str(HARD), R + str(HARD))
    deg = Counter(t for e in [*edges, *marks] for t in e)
    assert len(deg) == 14 and len(edges) == 18
    assert all(q == (2 if v in roots else 3) for v, q in deg.items())
    return fixed, roots, paths, soft, edges, marks


def cuts(graph):
    fixed, roots, paths, soft, edges, marks = graph
    for flags in product("LR", repeat=7):
        c = dict(fixed, **dict(zip("PZQWSab", flags)))
        if any(c[v] == c[w] for v, w in marks):
            continue
        # A join with two measured edges has just one unmeasured neighbour.
        if any(d == 3 and c[v] != c[w] for (v, w), d in edges.items()):
            continue
        cut = {e for e in edges if c[e[0]] != c[e[1]]}
        across = []
        for path in paths:
            hit = [e for e in path if e in cut]
            if len(hit) != 1 or c[hit[0][0]] != L:
                break
            across.extend(hit)
        if len(across) != 4:
            continue
        across.extend(e for e in soft if e in cut)
        assert cut == set(across)
        sides = []
        for side, root in zip((L,R),roots):
            points = {v for v in c if c[v] == side}
            internal = [(v,w,-d) for (v,w),d in edges.items() if c[v]==c[w]==side]
            seen = {root}
            for _ in internal:
                for v,w,d in internal:
                    if v in seen or w in seen:
                        seen.update((v,w))
            if seen != points:
                break
            at = [v if v in points else w for v,w in [*marks,*across]]
            sides.append((root,points,internal,at))
        if len(sides)==2:
            assert 4 <= len(across) <= 6
            word = "".join(c[v] for v in "PZQWSab")
            yield word, sides, [0, 0] + [1]*(len(across)-2), across


def defects(style, site, word):
    separate = style[0] in ("F", "B") and word[0] != word[1]
    remote = ((site.startswith("D") and word[3] != word[5]) or
              (site == "WN" and word[3] != word[4]))
    return separate, remote


def verify_chords(style, bad, sides, c, values):
    for serial, split in enumerate(bad):
        if not split:
            continue
        expected = ((0, 0, 0, 1, int(style.endswith("2")), int(style.endswith("1")), 1)
                    if serial == 0 else (0, 0, 0, 2, 1, 1, 2))
        for sign in (1, -1):
            perturbed = []
            for root, points, edges, at in sides:
                adj = []
                for a, b, q in edges:
                    if serial == 0:
                        delta = int(bool({"Q", "Z"} & {a, b}))
                    else:
                        delta = 2 if q == -3 else int(bool({"P", "Q", "W", "Z"} & {a, b}))
                    adj.append((a, b, q * 10 + sign * delta))
                perturbed.append((root, points, adj, at))
            v, _, _ = tr.values(perturbed, [10*x for x in c], 10)
            assert tuple(sign*(a-10*b) for a,b in zip(v, values)) == expected


def anchor(style, g, sides, c, y):
    n = len(y)
    assert c == [0, 0] + [1] * (n - 4)
    hard = {2, 3}
    soft = set(range(6, n))
    if style == "R":
        assert y[0][4] == y[1][5] == 2 and max(y[1][4], y[0][5]) <= 1
    else:
        f = int(style[1])-1
        assert y[f][4] == y[1-f][4] == y[1-f][5] == 2 and y[f][5] <= 1
    assert y[0][1] == (3 if style[0] in ("R", "C") else 2)
    assert y[2][3] <= 0 and y[4][5] <= 1
    assert all(y[i][k] <= 0 for i in (4, 5) for k in hard)
    assert all(y[i][j] <= 1+c[j-2] for i in (0,1) for j in range(2,n))
    assert all(y[i][k] <= 1 for i in soft for k in range(2,6))
    assert all(y[i][k] <= 2 for i in soft for k in soft if i != k)
    seen = hard.copy()
    for _ in soft:
        seen.update(k for k in soft-seen if any(y[k][i] == 1+c[i-2] for i in seen))
    assert soft <= seen
    total = 0
    for root, points, edges, at in sides:
        comp = {v:v for v in points}
        for v,w,t in edges:
            if (v,w) in g[3]:
                assert t == -2
                continue
            i,j = comp[v],comp[w]
            assert i != j
            for p in points:
                if comp[p] == j:
                    comp[p] = i
        total += len(edges)+1-len(points)
    assert total == 8-n


def scan(task):
    style, site, d8, d7 = task
    census = Counter()
    all_words = None
    local = {}
    records = []
    for place, left, right in product("jkN", tr.cores(), tr.cores()):
        if N not in left:
            continue
        g = graph(style, site, place, left, right)
        info = []
        for word, sides, c, across in cuts(g):
            n = len(c)+2
            u = n-6
            v, marks, spec = tr.values(sides,c)
            assert v == (0,-2*(2-u),-u,-u-2,-1,-1,-u-3)
            assert marks == ((1,1),(1,1)) and spec == (1,1,2,2)+(2,)*u
            assert spec == tuple(g[4][edge] for edge in across)
            bad = defects(style,site,word)
            rank = 17 - sum(bad)
            chk = tr.test_direction(sides, c, 6)
            assert chk == dict(dim=18,rank=rank,corank=18-rank,slope=11,
                               mD=-u,mU=-2*(2-u),mK=-u-2,tie=True), (task[:2],word,chk)
            verify_chords(style,bad,sides,c,v)
            census[n,rank] += 1
            info.append((word,n,rank))
            if any(bad):
                continue
            y = w5.green(sides,c)
            anchor(style,g,sides,c,y)
            idx = local.setdefault(y,len(local))
            if n == 8:
                value = dc.ordered(*(dc.masks_from_side(side,d8) for side in sides))
            elif n == 7:
                value = ring_key(sides,d7)
            else:
                value = side_descriptors(sides)
            records.append((place,left,right,word,idx,value))
        if all_words is None:
            all_words = info
        assert all_words == info
    return style,site,all_words,sorted((n,r,count) for (n,r),count in census.items()),records,list(local)


def side_descriptors(sides):
    out = []
    for root, points, edges, at in sides:
        labels = sorted(points)
        nums = {u:i for i,u in enumerate(labels)}
        out.append((nums[root],tuple(nums[u] for u in at),tuple((nums[u],nums[v],-q) for u,v,q in edges)))
    return tuple(out)


@lru_cache(None)
def support(y):
    import numpy as np
    r=len(y)-2
    c=(0,0)+(1,)*(r-2)
    e=tuple(tuple(int(i==j) for i in range(r)) for j in range(r))
    t=[tuple(e[i] for i in reversed(range(r)) if y[j][i+2]-c[i]==1) for j in (0,1)]
    cost=np.array([y[i+2][j+2]-c[j] for i in range(r) for j in range(r)]+[0],dtype=np.int32)
    edge,fd,(idx,row,col),fw=dr.forest_tables(r)
    D=sum(cost[a] for a in edge)
    W=(D[idx]+np.array(y[1][2:],dtype=np.int32)[row]
      +np.array(y[0][2:],dtype=np.int32)[col]-np.array(c,dtype=np.int32)[row])
    assert D.max()==r-4 and max(D.max()+y[0][1],W.max())==r-1
    det={fd[i]for i in np.flatnonzero(D==r-4)}
    win={fw[i]for i in np.flatnonzero(W==r-1)}
    tie=bool(win)
    if y[0][1]==3:
        win.update(det)
    return (e[:2],*t,tuple(sorted(det)),tuple(sorted(win))),tie


def solve(key):
    from scipy.optimize import linprog, OptimizeWarning
    import warnings
    mat=w5.matrix(key)
    labels=[j for j,seq in enumerate(key) for v in seq]
    n=len(labels)
    ub=[[-int(i==j) for i in range(n)]+[1] for j in range(n)]
    rhs=[0]*n
    ub.append([int(x==4)-int(x==0) for x in labels]+[1])
    rhs.append(0)
    for j in (1,2):
        ub.append([-int(x in (0,j)) for x in labels]+[1])
        rhs.append(-1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        res=linprog([0]*n+[-1],A_ub=ub,b_ub=rhs,A_eq=[list(row)+[0]for row in mat],
                    b_eq=[1]*len(mat),bounds=(0,None),method="highs-ds",
                    options={"threads":1,"parallel":False})
    if not res.success or res.x[-1]<1e-7:
        raise ValueError(("No positive weights",key,res.message))
    ws=[Fraction(float(a)).limit_denominator(10**6) for a in res.x[:-1]]
    w5.verify(key,ws)
    return ws


def ring_side(side, d):
    root, vertices, edges, at = side
    weights = dict.fromkeys(vertices, 0)
    for v, mask in zip(at, (1, 2, 4, 8, 32, 64, 16)):
        weights[v] |= mask
    adj = {v:[] for v in vertices}
    for k, (x, y, _) in enumerate(edges):
        adj[x].append((y, k))
        adj[y].append((x, k))

    def component(start, banned):
        seen = {start}
        todo = [start]
        while todo:
            x = todo.pop()
            for y, k in adj[x]:
                if k not in banned and y not in seen:
                    seen.add(y)
                    todo.append(y)
        return seen

    cycle, bridges = set(), []
    for k, (_, _, q) in enumerate(edges):
        to = vertices - component(root, {k})
        if not to:
            cycle.add(k)
        else:
            m = sum(weights[v] for v in to)
            assert d[m] == -q, (m, d[m], -q, side)
            bridges.append(m)
    bridges = tuple(sorted(bridges))
    if not cycle:
        assert len(bridges) == 5
        return (bridges,)
    ring = {v for k in cycle for v in edges[k][:2]}
    entry, = ring & component(root, cycle)
    groups, exps = [], []
    current, prev = entry, None
    while True:
        # The cyclic list is rooted at the component containing the current.
        v, k = next((v,k) for v,k in adj[current] if k in cycle and k != prev)
        exps.append(-edges[k][2])
        if v == entry:
            break
        groups.append(sum(weights[w] for w in component(v,cycle)))
        current, prev = v,k
    assert len(groups)+1 == len(exps) == len(cycle)
    if groups[0] > groups[-1]:
        groups.reverse()
        exps.reverse()
    return bridges, tuple(groups), tuple(exps)


def ring_key(sides,d):
    a,b = sorted((ring_side(side,d) for side in sides),key=len)
    assert len(a)==1 and len(b)==3
    return (a[0], *b)


def ring_data(base):
    import ring7
    ref=read_result("ring7.json.gz",base)
    assert [i for i, b in enumerate(ref["blocks"])
            if b["base"][0]*b["base"][1] and b["stats"]["pairs"]] == [133]
    profile=ref["profiles"][133]
    assert profile[0]==[1,1,0,0,1,0,0]
    d=[ring7.theta(profile,i) if i.bit_count()>1 else -1 for i in range(128)]
    hits=set()
    for a,(b,g,q),point in ring7.expand(ref["blocks"][133]):
        assert point==[0,0,1,1,1,1]
        hits.add((tuple(a),tuple(b),tuple(g),tuple(q)))
    assert len(hits) == ref["blocks"][133]["stats"]["pairs"]
    return hits,d

def scan_all(base, jobs=2):
    assert jobs in (1, 2)
    d8 = dc.degrees(read_result("profiles8.json.gz", base)["8"]["profiles"][1655])
    import ring7
    profile = read_result("ring7.json.gz", base)["profiles"][133]
    d7 = [ring7.theta(profile, i) if i.bit_count() > 1 else -1 for i in range(128)]
    tasks = [(style, site, d8, d7) for style, site in product(STYLES, SITES)]
    if jobs == 1:
        return [scan(task) for task in tasks]
    from concurrent.futures import ProcessPoolExecutor
    data = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for item in pool.map(scan, tasks):
            print("rank checked", item[0], item[1], len(item[4]), flush=True)
            data.append(item)
    return data

@lru_cache(None)
def six_side(side, perm):
    """Canonical rooted weighted graph with individually named terminal edges."""
    from itertools import permutations
    root, at, edges = side
    n = len({v for e in edges for v in e[:2]})
    tags = [0]*n
    for i, v in enumerate(at):
        tags[v] |= 1 << perm[i]
    tags[root] |= 64
    adj = [[] for _ in tags]
    for a, b, d in edges:
        adj[a].append((b,d))
        adj[b].append((a,d))

    def colors(sig):
        ids = {val:i for i,val in enumerate(sorted(set(sig)))}
        return tuple(ids[v] for v in sig)

    col = colors(tags)
    while True:
        q = colors([(col[v], tuple(sorted((d,col[u]) for u,d in e))) for v,e in enumerate(adj)])
        if q == col:
            break
        col = q
    blocks = [[v for v in range(n) if col[v] == c] for c in range(1+max(col))]
    # Refinement only accelerates an exact minimum over permutations of tied cells.
    def encode(order):
        j = {v:i for i,v in enumerate(order)}
        arcs = tuple(sorted((*dc.ordered(j[a],j[b]), d) for a,b,d in edges))
        return tuple(tags[v] for v in order), arcs
    return min(encode(sum(z, ())) for z in product(*(permutations(b) for b in blocks)))


P6 = tuple((0,1,2+i,3-i,4+j,5-j) for i,j in product((0,1),repeat=2))
P7 = tuple((0,1,2+i,3-i,4,5+j,6-j) for i,j in product((0,1),repeat=2))
M7 = dc.perm_tables([(*p, 7) for p in P7])


def six_key(sides):
    return min(dc.ordered(*(six_side(side,p) for side in sides)) for p in P6)


def ring_orbit(key):
    out = set()
    left, right, parts, exps = key
    for p in M7:
        group = tuple(p[x] for x in parts)
        a = tuple(sorted(p[x] for x in left))
        b = tuple(sorted(p[x] for x in right))
        if group[0] > group[-1]:
            out.add((a,b,group[::-1],exps[::-1]))
        else:
            out.add((a,b,group,exps))
    return out


def known_virtual(base, d7):
    """Build the comparable 6- and 7-leg keys from the old accepted words."""
    styles = {dr.code(s):s for s in dr.styles()}
    keys = {6:set(), 7:set()}
    sizes = Counter()
    for fname in ("double_routes.json.gz","shared_routes.json.gz"):
        ref = read_result(fname, base)
        for code, place, l, r, words in ref["labels"]:
            wanted = {w for w,i in words if ref['witnesses'][i]['n'] < 8}
            for word,sides,c,across in dr.cuts(dr.graph(styles[code],place,l,r)):
                if word not in wanted:
                    continue
                wanted.remove(word)
                n = len(c)+2
                if n == 6:
                    keys[n].add(six_key(side_descriptors(sides)))
                elif n == 7:
                    keys[n].add(min(ring_orbit(ring_key(sides,d7))))
                else:
                    raise ValueError(n)
                sizes[n] += 1
            assert not wanted
    assert sizes == Counter({6:3915,7:13905})
    return keys


def flip_ab(record):
    style, site, place, l, r, word = record
    def swap(core):
        return tuple(sorted(v ^ (A | B) if bool(v & A) != bool(v & B) else v for v in core))
    return style,site,place,swap(l),swap(r),word[:-2]+word[-2:][::-1]


def validate_keys(data, base):
    ring, d7 = ring_data(base)
    profile = read_result("profiles8.json.gz",base)["8"]["profiles"][1655]
    group = dc.stabilizer(profile)
    transform = dc.permuter(dc.perm_tables(group))
    ref8 = read_result("double_compare.json.gz",base)
    need8 = {(tuple(z[3:9]),tuple(z[9:15])): ref8["classes"][z[0]]
             for z in ref8["orbits"] if z[0] >= 2}
    prior = known_virtual(base, d7)
    keys = {n:defaultdict(list) for n in (6,7,8)}
    seen7 = set()
    ring_lengths = Counter()
    for style,site,_,_,records,ys in data:
        for place,l,r,word,i,key in records:
            n = len(ys[i])
            if n == 8:
                tag = dc.local_class(key)
                if style == "R":
                    assert tag == "remote_join"
                elif style[0] == "C":
                    assert tag == "collinear_join"
                else:
                    near = (style[0] == "F") == (word[0] == "R")
                    assert tag == ("remote_near" if near else "bridge_near")
                lab = min(transform(key,j) for j in range(len(group)))
                assert need8[lab] == tag
            elif n == 7:
                images = ring_orbit(key)
                assert images <= ring
                seen7.update(images)
                ring_lengths[len(key[3])] += 1
                lab = min(images)
            else:
                lab = six_key(key)
            keys[n][lab].append((style,site,place,l,r,word))
    assert keys[8].keys()==need8.keys()
    collisions = []
    overlaps = {}
    stats = {}
    for n, table in keys.items():
        if n < 8:
            overlaps[str(n)] = len(table.keys() & prior[n])
        counts = Counter()
        for lab, members in table.items():
            counts[len(members)] += 1
            first = members[0]
            expected = {first,flip_ab(first)} if first[1] == "WN" else {first}
            if len(members) != len(expected) or set(members) != expected:
                collisions.append([n, members])
        stats[str(n)] = dict(orbits=len(table),multiplicity={str(k):v for k,v in counts.items()},
                             digest=digest(sorted(table)))
    print("graph-key statistics", stats, "old overlap", overlaps,
          "non-WN collisions",len(collisions),flush=True)
    if collisions:
        raise ValueError(("unexplained repeated keys", len(collisions), collisions[:3]))
    assert not any(overlaps.values()), overlaps
    prior7 = {v for lab in prior[7] for v in ring_orbit(lab)}
    assert prior7.isdisjoint(seen7) and prior7 | seen7 == ring
    assert len(prior7) == 54000 and len(seen7) == 43470
    return dict(by_n=stats, previous_overlap=overlaps, lab7_count=len(seen7),bank7_count=len(ring),
                previous_by_n={str(n):len(v) for n,v in prior.items()},previous7_count=len(prior7),
                lab7_digest=digest(sorted(seen7)),previous7_digest=digest(sorted(prior7)),
                ring_lengths={str(k):v for k,v in ring_lengths.items()})

def certificates(data, reference=None):
    ys = sorted({y for style,site,words,census,records,gs in data for y in gs})
    support_info = {y:support(y) for y in ys}
    assert all(both for key,both in support_info.values())  # a mixed term always wins
    indices, rec = {}, []
    slacks, clears, weights = [], [], []
    for i,k in enumerate(sorted(set(key for key,_ in support_info.values()))):
        if reference is None:
            ws = solve(k)
        else:
            saved = reference["witnesses"][i]
            assert freeze(saved["supports"]) == k
            ws = list(map(Fraction,saved["weights"]))
        coeffs = w5.verify(k,ws)
        R0, A1, A2, D0, W0 = coeffs
        n = len(k[0][0])+2
        indices[k] = i
        slacks.extend([R0-W0,R0+A1-1,R0+A2-1])
        clears.append((n-2)*D0+A1+A2+(n-1)*W0)
        weights.append(min(ws))
        rec.append(dict(n=n,supports=k,weights=list(map(str,ws)),sums=list(map(str,coeffs))))
    labels = []
    totals, freq, win = Counter(), defaultdict(Counter), Counter()
    atlas = {}
    units = 0
    for style,site,words,census,records,gs in data:
        atlas[style+"_"+site] = dict(words=words,census=census,green=len(gs))
        units += 135
        for n,r,count in census:
            totals[f"{n}:{r}"] += count
        for place,l,r,word,i,_ in records:
            y = gs[i]
            k,mixed = support_info[y]
            n = len(y)
            kind = style[0]
            freq[kind][str(n)] += 1
            win["direct_and_mixed" if y[0][1] == 3 else "mixed_only"] += 1
            labels.append((style,site,place,l,r,word,indices[k]))
    assert len(labels)==sum(v for k,v in totals.items() if k.endswith(":17"))
    return dict(templates=units,rank_counts=dict(totals),families=dict(freq),kernel_terms=dict(win),
                cases=atlas,labels=labels,witnesses=rec,green_digest=digest(ys),
                green_count=len(ys),supports_by_n=dict(Counter(str(x["n"]) for x in rec)),
                support_digest=digest(sorted(indices)),smallest_slack=str(min(slacks)),
                min_weight=str(min(weights)),max_clear=str(max(clears)))


def assemble(raw,base=RESULTS,reference=None):
    data = freeze(raw)
    report = certificates(data,reference)
    print("weights checked",len(report["witnesses"]),report["smallest_slack"],
          report["min_weight"],report["max_clear"],flush=True)
    report["rank_digest"] = digest(data)
    report["coverage"] = validate_keys(data,base)
    return report


def compute(base=RESULTS, jobs=2, reference=None):
    return assemble(scan_all(base,jobs),base,reference)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=RESULTS)
    ap.add_argument("--jobs",type=int,default=2,choices=(1,2))
    ap.add_argument("--reuse-rank",action="store_true",help="reuse the saved full rank audit")
    args = ap.parse_args()
    if args.reuse_rank:
        raw = read_result("extra_routes_rank.json.gz",args.out)
    else:
        raw = scan_all(args.out,args.jobs)
        save_result("extra_routes_rank.json.gz",raw,args.out)
    report = assemble(raw,args.out)
    save_result("extra_routes.json.gz",report,args.out)
    print(report["families"],report["rank_counts"],report["coverage"],flush=True)
