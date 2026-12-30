"""Build both placements of the near splitting in all single-Y cuts (§105)."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json

from common import RESULTS, read_result, save_result
from single_shapes import unpack
from ring7 import expand
from local_rank import test_direction

H, S, A, B, X, Y, K, J = (1 << i for i in range(8))
Q = K | J
HARD = Q | A | B | H
N = H | Q
KINDS = ("W-A", "W-N", "D+", "D-")


def mixed(m):
    return m ^ Q if (bool(m & K) != bool(m & J)) else m


@lru_cache(None)
def skeletons(near, has_n):
    bits = (H, A, B, Q) if near else (H, A, B, K, J)
    masks = sorted(sum(x) for k in range(2, len(bits)) for x in combinations(bits, k))
    result = []
    for t in combinations(masks, len(bits)-2):
        if any(i & j not in (0, i, j) for i, j in combinations(t, 2)):
            continue
        if has_n:
            shift = [i for i in t if i & H and i & Q and not i & (A | B)]
            choices = [i for i in (*bits, *t) if any(i & m == i for m in shift)]
        else:
            choices = [0]
        for at in choices:
            closed = Q in t and at not in (K, J)
            flip = (tuple(sorted(mixed(x) for x in t)), mixed(at))
            result.append((t, at, closed, (t, at) <= flip))
    return result


@lru_cache(None)
def side(tag, near, tree, at):
    """Hard part. The vertex n is inserted just above the chosen subtree."""
    nodes = {i: tag+str(i) for i in (*tree, HARD)}
    links = []
    ports = {}
    for i in (*tree, H, A, B, *((Q,) if near else (K,J))):
        parent = min((j for j in nodes if i != j and i & j == i), key=int.bit_count)
        v = nodes[parent]
        if i == at:
            links.append((v, "n", 1))
            v = "n"
        if i in tree:
            power = int(not i & (A | B))
            if i == Q and at not in (K,J):
                power = 2
            links.append((v, nodes[i], power))
        else:
            ports[i] = v
    return nodes[HARD], tuple(nodes.values()), tuple(links), ports


def diagram(real, near, other, mode, kind, flag):
    # P and D are on the left. For a virtual cut the unsplit hard endpoint
    # is on the right, before identifying the orientation of the hard mark.
    Z, sigma, aa, bb = flag
    a, b = ("L","R") if real else ("R","L")
    n = side(a, True, *near[:2])
    o = side(b, False, *other[:2])
    points = {i: a for i in n[1]}
    points.update({i: b for i in o[1]})
    points.update(P="L", D="L", W="R", n=sigma, Z=Z, a=aa, b=bb)
    roots = {a: n[0], b: o[0]}
    left, right = (n[3], o[3]) if real else (o[3], n[3])
    edges = [*n[2], *o[2]]
    at = {}
    if mode == "KJ":
        top, direct = "P", {K: "D", J: "D"}
    else:
        top = "D"
        direct = {K: "P" if mode == "K" else "D", J: "P" if mode == "J" else "D"}
    e = (n[3][Q], top, 2)
    edges += [e, ("P","D",2)]
    if not real:
        at[Q] = e
    for i in (K, J):
        e = (direct[i], o[3][i], 2)
        edges.append(e)
        if real:
            at[i] = e
    for i in (H,A,B):
        mid = [] if i == H else (["b"] if i == B else
             {"D+": ["W","a"], "D-": ["a","W"]}.get(kind, ["a"]))
        path = [left[i],*mid,right[i]]
        for l, r in zip(path, path[1:]):
            e = (l, r, 1)
            if points[l] != points[r]:
                assert points[l] == "L" and i not in at
                at[i] = e
            edges.append(e)
    soft = [("Z","b")]
    soft += [("Z","W"), ("W","a")] if kind == "W-A" else [("Z","a")]
    soft += [("n","W"), ("W","Z")] if kind == "W-N" else [("n","Z")]
    cross = []
    for l,r in soft:
        edges.append((l,r,2))
        if points[l] != points[r]:
            cross.append((l,r,2))
    order = [at[H], ("P","W",0), at[A], at[B], *cross]
    order.extend((at[K],at[J]) if real else (at[Q],))
    assert len(points) == 14 and len(edges) == 19
    assert sum(points[i] != points[j] for i,j,d in edges) == len(order)-1
    sides = []
    for col in ("L","R"):
        verts = {v for v,t in points.items() if t == col}
        internal = [(i,j,-d) for i,j,d in edges if i in verts and j in verts]
        ends = [i if i in verts else j for i,j,_ in order]
        sides.append((roots[col], verts, internal, ends))
    return sides


def generated(base, virtual, size):
    data = read_result("tree_routes.json", base)["flags"]
    for kind in KINDS:
        for sigma in ("L","R"):
            ns = (sigma == "R" if virtual else sigma == "L")
            for near, other in product(skeletons(True, ns), skeletons(False, not ns)):
                closed, canon = other[2:]
                modes = (("J", "KJ") if canon else ("J",)) if virtual else ("K","J","KJ")
                for flag in data[kind][sigma][str(size-1+int(virtual))]:
                    for mode in modes:
                        g = diagram(not virtual, near, other, mode, kind, flag)
                        assert len(g[0][3]) == size
                        yield ("closed" if closed else "open", "W" if kind[0]=="W" else "D",
                               "parent" if mode == "KJ" else "branch", sigma), kind, flag, g


def hard_counts():
    table = {}
    for near, ns in product([True,False], repeat=2):
        values = skeletons(near,ns)
        table[f"{'single' if near else 'pair'}_{int(ns)}"] = [
            len(values), sum(t[2] for t in values), sum(t[3] for t in values)]
    assert [len(skeletons(x,y)) for x,y in product([True,False], repeat=2)] == [9,15,117,105]
    return table


def signature(g, n, p7):
    """Unique exact tree or rooted polygon key, retaining every uncut order."""
    root, verts, internal, at = g
    leaves = defaultdict(int)
    neighbors = defaultdict(list)
    for i,v in enumerate(at):
        leaves[v] |= 1<<i
    for k,(i,j,d) in enumerate(internal):
        neighbors[i].append((j,k))
        neighbors[j].append((i,k))
    cycle = len(internal)==len(verts)
    assert len(internal) in (len(verts)-1, len(verts))
    ring = set()
    if cycle:
        stack = [v for v in verts if len(neighbors[v]) <= 1]
        ring = set(verts)
        while stack:
            v = stack.pop()
            if v not in ring:
                continue
            ring.remove(v)
            for w,k in neighbors[v]:
                if w in ring and sum(x in ring for x,_ in neighbors[w]) <= 1:
                    stack.append(w)
        assert len(ring) >= 2
    masks, groups, powers = [], [], []
    def dfs(v, parent=-1, inner=False):
        m = leaves[v]
        if v in ring and not inner:
            now, step = v, -1
            while True:
                w,z = next((w,k) for w,k in neighbors[now] if w in ring and k != step)
                powers.append(-internal[z][2])
                if w == v:
                    break
                grp = dfs(w, inner=True)
                assert not m & grp and grp > 0
                m |= grp
                groups.append(grp)
                now, step = w, z
        for w,k in neighbors[v]:
            if k==parent or (v in ring and w in ring):
                continue
            a = dfs(w,k)
            assert not m & a
            masks.append((a, -internal[k][2]))
            m |= a
        return m
    assert dfs(root)==(1<<n)-1
    assert len(masks)+len(powers)==len(internal)
    expected = mask_powers(n, p7)
    for m,d in masks:
        assert d == expected[m], (m,d,expected[m],g)
    if groups and groups[0] > groups[-1]:
        groups.reverse()
        powers.reverse()
    return bytes(sorted(m for m,d in masks)), bytes(groups), bytes(powers)


@lru_cache(None)
def mask_powers(n, p7):
    from math import inf
    pair = (n==8 or p7==3)
    off = n-(2 if pair else 1)
    soft = [i == 1 or 4 <= i < off for i in range(n)]
    def order(i,j):
        c = (2 if i >= off and pair else
             int((i < 2 or i>=off) and (j < 2 or j>=off)))
        return int(soft[i])+int(soft[j])+c
    return [min((order(i,j) for i,j in combinations(range(n),2)
                if m>>i&1 and m>>j&1), default=inf) for m in range(1<<n)]


@lru_cache(None)
def swaps(n, kind, virtual):
    def exch(a,b):
        return bytes(x ^ (a|b) if bool(x&a) != bool(x&b) else x for x in range(256))
    I = bytes(range(256))
    ab = (I,) if kind=="W-N" else (I,exch(4,8))
    xy = (I,exch(16,32)) if n==8 or (virtual and n==7) else (I,)
    return [i.translate(j) for i,j in product(ab,xy)]


def real_keys(info, g, n, virtual):
    sig = sorted((signature(u,n,6 if virtual else 3) for u in g), key=lambda a:len(a[1]))
    for perm in swaps(n,info,virtual):
        l,r = (bytes(sorted(q[0].translate(perm))) for q in sig)
        if n==8:
            yield min(l,r)+max(l,r)
        else:
            group = sig[1][1].translate(perm)
            powers = sig[1][2]
            if group[0]>group[-1]:
                group, powers = group[::-1],powers[::-1]
            yield (l,r,group,powers)


def scan_high(base):
    ds = read_result("single_shapes.json.gz",base)["by_id"]["36"]
    assert ds["shares"]==[[0,0,1,1,1,1]]
    n8 = set()
    for code in ds["fibres"]:
        for a,b,_ in unpack(code,ds["shares"]):
            n8.add(min(a,b)+max(a,b))
    assert len(n8)==185490
    ring = read_result("ring7.json.gz",base)
    def ring_index(index):
        out = set()
        for left, (br,grp,d), pos in expand(ring["blocks"][index]):
            if max(d) != 2:
                continue
            if index==6:
                peaks = [j for j,v in enumerate(d) if v==2]
                if sum(grp[peaks[0]:peaks[-1]])!=66:
                    continue
            out.add((bytes(left), bytes(br),bytes(grp),bytes(d)))
        return out
    n73,n76 = ring_index(3),ring_index(6)
    counts = Counter()
    for size, virtual, needed in [(8,False,n8),(7,False,n73),(7,True,n76)]:
        have = set()
        for key, kind, flag, g in generated(base,virtual,size):
            if virtual and key[0]=="closed":
                counts[size, "one-scale", *key] += len(swaps(size,kind,virtual))
                continue
            for k in real_keys(kind,g,size,virtual):
                assert k not in have, (key,k,kind,flag)
                have.add(k)
                counts[size, ("virtual" if virtual else "real"), *key] += 1
        assert have==needed, (size,virtual,len(have),len(needed),
            next(iter(have-needed),None),next(iter(needed-have),None))
    return counts

def scan_low(base):
    counts = Counter()
    ranks = Counter()
    for size, virtual in [(6,False),(6,True),(5,True),(7,True)]:
        for key, kind, flag, g in generated(base,virtual,size):
            if size == 7 and key[0] != "closed":
                continue
            res = test_direction(g, [0,0]+[1]*(size-4), 6)
            assert res["corank"] == 1 and res["slope"] == 10 and res["tie"], (size,key,kind,flag,g,res)
            rankkey = (size, int(virtual), res["dim"], res["rank"], res["slope"])
            ranks[rankkey] += 1
            if size == 7:
                continue  # already counted in scan_high
            name = "one-scale" if virtual and key[0]=="closed" else "virtual" if virtual else "real"
            counts[size, name, *key] += len(swaps(size,kind,virtual))
    return counts, ranks



def witnesses(base, certs=None):
    from fractions import Fraction
    from common import freeze
    from witness5 import support, green, verify
    ref = {}
    for i,item in enumerate(read_result("witness5.json.gz",base)["records"]):
        k = freeze(item["supports"])
        cr,cs,ch,cd,cw = verify(k, list(map(Fraction,item["positive"])))
        assert 6*cd+cs+ch+7*cw < 10
        ref[k] = i

    @lru_cache(None)
    def key_for(y, pair):
        n = len(y)
        col = list(range(n-1-int(pair),n))
        soft = list(range(4,col[0]))
        hard = {2,3}
        assert y[2][3]<=0 and y[0][1]<=1
        assert all(y[1][i]==2 for i in col) and max(y[0][i] for i in col)==1
        assert all(y[i][a]<=0 for i in col for a in hard)
        assert not pair or y[n-1][n-2]==2
        assert all(y[0][i]<=int(i>=4) and y[1][i]<=1+int(i>=4) for i in range(2,n))
        assert all(y[j][i]<=1 for j in soft for i in [2,3,*col])
        assert all(y[j][i]<=2 for j in soft for i in soft)
        seen = hard.copy()
        for _ in soft:
            seen.update(j for j in soft if any(y[j][i]==1+int(i>=4) for i in seen))
        assert set(soft)<=seen
        bins = [[1],[0],[2],[3],col,*([x] for x in soft)]
        red = tuple(tuple(-100 if i==j else max(y[a][b] for a in p for b in q)
                    for j,q in enumerate(bins)) for i,p in enumerate(bins))
        return support(red)
    counts = Counter()
    for size,virtual in ((5,True),(6,True),(6,False),(7,True),(7,False),(8,False)):
        for key,kind,flag,g in generated(base,virtual,size):
            y = green(g,[0,0]+[1]*(size-4))
            z = key_for(y,not virtual)
            counts[size,int(virtual),z] += 1
    missing = sorted({k for _,_,k in counts if k not in ref})
    assert len(missing) == 8
    assert sum(counts.values()) == 189810
    known = len(ref)
    extra = []
    for i,k in enumerate(missing):
        if certs is None:
            from witness5 import solve
            ws = solve(k)
        else:
            assert freeze(certs[i]["supports"]) == k
            ws = list(map(Fraction,certs[i]["positive"]))
        cr,cs,ch,cd,cw = verify(k,ws)
        assert 6*cd+cs+ch+7*cw < 10
        ref[k] = known+i
        extra.append(dict(supports=k,positive=list(map(str,ws))))
    return {"canonical": sum(counts.values()),
            "support_ids": sorted({ref[k] for _,_,k in counts}),
            "additional_offset":known, "extra":json.loads(json.dumps(extra)),
            "support_counts":sorted([n,v,ref[k],t] for (n,v,k),t in counts.items())}


def compute(base=RESULTS, certs=None):
    hard = hard_counts()
    high = scan_high(base)
    low, ranks = scan_low(base)
    all_counts = high + low
    totals = Counter()
    for key, n in all_counts.items():
        totals[key[:3]] += n
    def rows(counter):
        return [list(k)+[v] for k,v in sorted(counter.items())]
    return {"hard_total_closed_canonical":hard, "counts":rows(all_counts),
            "witness":witnesses(base,certs),
            "fields":["N","type","bridge","remote","near","N_side","multiplicity"],
            "totals":rows(totals), "rank_fields":["N","virtual","dim","rank","slope","tests"],
            "direct_rank":rows(ranks)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS)
    args = p.parse_args()
    out = compute()
    save_result("adjacent.json",out,args.out)
    print(json.dumps(out["totals"]))

