"""Eight-real single-soft marked trees, retaining each labelled insertion site.

Recover the fine pairs in a stream.  A fibre stores the two five-mask cores
once, followed by the two sibling masks and the share-vector slot for each
pair.  No ordering convention for the physical left/right amplitude is used.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, groupby
from pathlib import Path
import subprocess
import tempfile

import external as ext
from common import RESULTS, ROOT, digest, read_result, save_result
from trees8 import read_profiles, slope

# The normalized hard and soft marks occupy bits 0 and 1.
H, S, K, ALL = 1, 2, 128, 255
NATURAL = (15, 35, 36, 40, 41, 113)
EXTRA = (114, 115, 461)
REFLECTED = (982, 1002, 1003, 1007, 1008, 1080, 1081, 1082, 1428)
TWO = 1655
TEMP = ROOT / ".tmp" / ".tmp_n3lo_logs" / "single_shapes"


def swap(a, b):
    return bytes((m ^ a ^ b if bool(m & a) != bool(m & b) else m) for m in range(256))


def check_flip(profiles, by_id):
    trans = swap(H, S)
    offsets = [(i, j) for i in range(8) for j in range(i)]
    perm = [1, 0, 2, 3, 4, 5, 6, 7]
    bit = [1 << offsets.index(tuple(sorted((perm[i], perm[j]), reverse=True))) for i, j in offsets]
    for a, b in zip(NATURAL + EXTRA, REFLECTED, strict=True):
        e, d = profiles[a]
        assert profiles[b] == [[e[i] for i in perm], [[d[i][j] for j in perm] for i in perm]]
        target = []
        for row in by_id[a]:
            used = sum(m for j, m in enumerate(bit) if row[3] >> j & 1)
            target.append([b, *row[1:3], used, *row[4:11], *sorted(trans[z] for z in row[11:])])
        assert sorted(target) == sorted(by_id[b])


def expand(rows, profiles):
    """Same recover_pairs binary as trees8.recover, without a multi-GB list."""
    TEMP.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=TEMP) as td:
        fname = Path(td) / "input.txt"
        pfile = Path(td) / "profiles.txt"
        fname.write_text("".join("X " + " ".join(map(str, [r[0], r[1], *r[3:]])) +
                                 "\n" for r in rows), encoding="ascii")
        pfile.write_text(ext.profile_input(8, profiles), encoding="ascii")
        args = [str(ext.build("recover_pairs")), str(fname), "expand"]
        seen, number, last = 0, 0, -1
        with pfile.open("rb") as inp, subprocess.Popen(args, stdin=inp, stdout=subprocess.PIPE) as proc:
            for line in proc.stdout:
                if line.startswith(b"P "):
                    j, *v = map(int, line[2:].split())
                    assert len(v) == 12 and j == last
                    seen += 1
                    number += 1
                    yield rows[j][0], j, bytes(v[:6]), bytes(v[6:])
                elif line.startswith(b"R "):
                    j, loose, exact = map(int, line[2:].split())
                    assert j == last + 1 and [loose, exact] == rows[j][1:3]
                    assert last < 0 or number == rows[last][2]
                    last, number = j, 0
                else:
                    assert line.split() == [b"S", b"8", str(len(rows)).encode(), str(seen).encode()]
                    assert number == rows[last][2] and last + 1 == len(rows)
            assert proc.wait() == 0 and seen == sum(r[2] for r in rows)


def parent(tree, mask):
    return next((x for x in tree if x != mask and x & mask == mask), ALL)


def delete(tree, marks):
    full = ALL ^ marks
    out = {q & full for q in tree}
    return bytes(sorted(q for q in out if q != full and q.bit_count() > 1))


def insert(core, mask):
    assert mask in core or mask.bit_count() == 1 or mask == ALL ^ S
    remade = [v | S if v != mask and mask & v == mask else v for v in core]
    if mask != ALL ^ S:
        remade.append(mask | S)
    else:
        remade.append(mask)
    return bytes(sorted(remade))


def unpack(code, shares):
    """Yield both six-mask trees (as bytes) and their share vector."""
    raw = bytes.fromhex(code)
    assert len(raw) > 10 and (len(raw) - 10) % 3 == 0
    for p in range(10, len(raw), 3):
        a, b, slot = raw[p:p+3]
        yield insert(raw[:5], a), insert(raw[5:10], b), shares[slot]


def stats(records):
    return [[*key, n] for key, n in sorted(records.items())]


def twin_cores(pairs):
    """Double-marked reference transported to the physical ordering of profile 40."""
    trans = swap(H, K)
    full, reduced = set(), set()
    for _, _, left, right in pairs:
        x, y = (bytes(sorted(v.translate(trans))) for v in (left, right))
        full.add(min(x, y) + max(x, y))
        x, y = delete(x, S | K), delete(y, S | K)
        reduced.add(min(x, y) + max(x, y))
    assert len(full) == 220860 and len(reduced) == 810
    return full, reduced


def projections(i, profile, base):
    """Delete one more leaf, with the measured edge kept in both trees."""
    if i in EXTRA:
        return ()
    indices = {15: (2, 3, 4), 35: (6, 7), 36: (6, 7), 40: (7,), 41: (4, 5, 6), 113: (6, 7)}
    e, lab = profile
    e0, lab0 = read_profiles(7, base)[6]
    maps = []
    for q in indices[i]:
        rest = [j for j in range(2, 8) if j != q]
        order = [0, 1] + sorted(rest, key=lambda j: (lab[0][j], e[j], j))
        assert [e[j] for j in order] == e0
        assert [[lab[j][k] for k in order] for j in order] == lab0
        maps.append(bytes(sum(1 << j for j, bit in enumerate(order) if x >> bit & 1)
                          for x in range(256)))
    return tuple(maps)


def analyse(i, profile, pairs, rows, twins, fifth, base):
    e, lam = profile
    assert e[:2] == [0, 1] and max(e) == 1
    hard = sum(1 << j for j in range(8) if e[j] == 0)
    soft = ALL ^ hard ^ S
    tight = sum(1 << j for j in range(2, 8) if lam[0][j])
    jet = tight & hard
    recoil = hard ^ H ^ jet
    assert tight & soft == (K if i == 40 else 0)
    legs = tuple(1 << j for j in range(2, 8) if recoil >> j & 1)
    natural = tuple(e[j] + lam[0][j] for j in range(2, 8))
    shares = sorted({tuple(r[4:10]) for r in rows if r[0] == i})
    assert (shares == [natural]) == (i in NATURAL)
    assert (natural in shares) == (i in NATURAL)
    slot = {j: shares.index(tuple(r[4:10])) for j, r in enumerate(rows) if r[0] == i}
    d = [min((e[j] + e[k] + lam[j][k] for j, k in combinations(range(8), 2)
              if x >> j & 1 and x >> k & 1), default=-1) for x in range(256)]
    maps = projections(i, profile, base)

    @lru_cache(None)
    def reduced(tree):
        candidates = []
        for table in maps:
            masks = {m for m in tree.translate(table) if m.bit_count() >= 2 and m != 127}
            assert len(masks) == 5
            candidates.append(bytes(sorted(masks)))
        return tuple(candidates)

    def role(m):
        if not m & hard:
            return "W"
        return ("h" * (m & H) + "j" * (m & jet).bit_count() + "a" * (m & recoil).bit_count() +
                "k" * bool(m & soft & tight) + "x" * (m & soft & ~tight).bit_count())

    @lru_cache(None)
    def describe(core, remaining):
        # Each maximal pure soft clade gives one terminal on a hard trunk.
        pure = tuple(q for q in core if not q & hard)
        single = tuple(1 << j for j in range(8) if remaining >> j & 1)
        clades = tuple(q for q in pure + single if not any(q < y and q & y == q for y in pure))
        assert sum(clades) == remaining
        terminals = tuple((x, parent(core, x) & hard) for x in clades)
        assert all(m for _, m in terminals)
        # A two-edge parallel loop is distinguished by the common two-leaf clade.
        return terminals, tuple(x for x in pure if x.bit_count() == 2)

    @lru_cache(None)
    def side(tree):
        k = parent(tree, S) ^ S
        core = delete(tree, S)
        assert len(core) == 5 and insert(core, k) == tree
        blocked = 0
        for m in tree:
            if (m & hard).bit_count() >= 2 and d[m] > 0:
                blocked |= m & recoil
        if (k & hard).bit_count() == 1:
            blocked |= k & recoil
        # Exclude a possible second insertion on this very recoil line.
        if i == 40:
            other = parent(tree, K) ^ K
            if k == K:
                k0 = other0 = parent(tree, S | K) ^ (S | K)
                mode = "C"
            else:
                k0, other0 = k & ~K, other & ~S
                if k == (other | K):
                    mode = "ks"
                elif other == (k | S):
                    mode = "sk"
                else:
                    mode = "D"
            assert k0 and other0
            for v in (k0, other0):
                if (v & hard).bit_count() == 1:
                    blocked |= v & recoil
            bare = delete(tree, S | K)
            assert len(bare) == 4
            dual = (bare, mode, role(k0), role(other0), describe(bare, soft ^ K))
        else:
            dual = ()
        return core, k, role(k), describe(core, soft), blocked, dual

    @lru_cache(None)
    def components(side1, side2, remaining):
        terminals = side1[0] + side2[0]
        out = []
        while remaining:
            hit = remaining & -remaining
            last = 0
            while hit != last:
                last = hit
                for clade, m in terminals:
                    if hit & clade:
                        hit |= clade
            remaining ^= hit
            mask = tuple(sorted(m for clade, m in terminals if clade & hit))
            nr, nt = hit.bit_count(), len(mask)
            name = {(1, 2): "I", (2, 3): "Y", (3, 4): "F", (3, 3): "T"}[nr, nt]
            if name == "T" and set(side1[1]) & set(side2[1]):
                name = "B"
            out.append((name, hit, mask))
        return tuple(sorted(out))

    @lru_cache(None)
    def geometry(parts, blocked):
        graph = "+".join(x[0] for x in parts)
        sites = "/".join(".".join(sorted(role(m) for m in ms)) for _, _, ms in parts)
        group, = [v for v in parts if v[0] != "I"]
        name, hit, ms = group
        available = []
        for b in legs:
            if b & blocked:
                continue
            n = ms.count(b)
            if not n or n > len(ms) - 2:
                continue
            if any(b & x for _, f, more in parts if f != hit for x in more):
                continue
            available.append(n)
        choice = "one" if 1 in available else ("ordered" if available else "none")
        return graph, sites, choice

    @lru_cache(None)
    def far_route(far, its, other, parts):
        if far & hard:
            return "D" + str((far & recoil).bit_count())
        name, hit, _ = next(v for v in parts if v[1] & far)
        assert far & hit == far
        if name == "I":
            return "I"
        for x, m in its[0]:
            if x == far:
                return "W-" + role(m)
        if far.bit_count() == 1:
            for x, m in other[0]:
                if x == far:
                    return "W-" + role(m)
        return "W-in"

    @lru_cache(None)
    def exchange(parts, blocked, route, choice):
        if choice != "none":
            return "isolated"
        if route == "I":
            return "source-on-I"
        (_, _, single), (_, _, star) = parts
        assert len(single) == 2 and len(star) == 3
        for b in legs:
            if b & blocked or star.count(b) != 1 or single.count(b) != 1:
                continue
            other, = [x for x in single if x != b]
            if d[b | other] == 0:
                return "scalar"
        return "other"

    fibres = defaultdict(bytearray)
    sites = Counter()
    shapes = Counter()
    placement = Counter()
    duals = Counter()
    detail = Counter()
    select = Counter()
    locations = Counter()
    near = Counter()
    contact = Counter()
    bridge = Counter()
    projected = Counter()
    fifth_images = set()
    ref = set()
    six = set()
    examples = {}
    for _, rid, l, r in pairs:
        x, k1, u, a, bl, z1 = side(l)
        y, k2, v, b, br, z2 = side(r)
        if (x, k1) <= (y, k2):
            fibres[x+y].extend((k1, k2, slot[rid]))
        else:
            fibres[y+x].extend((k2, k1, slot[rid]))
        parts = components(a, b, soft)
        graph, attach, choice = geometry(parts, bl | br)
        if maps:
            valid = 0
            for left, right in zip(reduced(l), reduced(r)):
                pair = left + right if left <= right else right + left
                if pair in fifth:
                    valid += 1
                    fifth_images.add(pair)
            projected[graph, valid] += 1
        shapes[graph, choice] += 1
        sites[graph, attach] += 1
        placement[graph, *sorted((u, v))] += 1
        if i == 40:
            X, p, us, uk, ax = z1
            Y, q, vs, vk, bx = z2
            six.add(min(X, Y) + max(X, Y))
            subgraph, _, clean = geometry(components(ax, bx, soft ^ K), bl | br)
            assert subgraph == "Y"
            twin = int(l + r in twins[0])
            if twin:
                ref.add(l + r)
            modes = tuple(sorted((p, q)))
            duals[graph, *modes, twin] += 1
            code = tuple(sorted((p + ":" + us + "." + uk, q + ":" + vs + "." + vk)))
            detail[graph, *code, twin, clean] += 1
            select[graph, str(twin), clean] += 1
            example = (graph, *modes, twin, clean)
        else:
            if u not in ("j", "jj"):
                assert v in ("j", "jj")
                u, v, k1, k2, a, b = v, u, k2, k1, b, a
            assert v == "W" or v.startswith("a")
            if u == "jj":
                assert i in (36, 115) and d[k1] == d[k1 | S] == 2
            else:
                assert k1.bit_count() == 1 and d[k1 | S] == 2
            route = far_route(k2, b, a, parts)
            locations[graph, u, route, choice] += 1
            select[graph, u + ("W" if v == "W" else "D"), choice] += 1
            if i == 36:
                shifted = (jet | S) in l or (jet | S) in r
                near[u, int(shifted), int(jet in l) + int(jet in r)] += 1
            if i == 41 and graph == "F":
                ends = parts[0][2]
                hot = [mask for mask in ends if mask.bit_count() > 1 and d[mask] == 0]
                assert len(hot) <= 1
                if hot:
                    fixed = [mask for mask in ends if mask not in hot]
                    assert all(q in fixed for q in legs) and any(q & (H | jet) for q in fixed)
                contact[len(hot), "W" if v == "W" else "D", choice] += 1
            elif i == 41 and graph == "I+Y":
                bridge[exchange(parts, bl | br, route, choice), route] += 1
            example = (graph, u, route, choice)
        examples.setdefault(example, [list(l), list(r), slot[rid]])

    encoded = []
    fibres_by_size = Counter()
    counts = Counter()
    for key, raw in sorted(fibres.items()):
        records = [raw[j:j+3] for j in range(0, len(raw), 3)]
        records.sort()
        assert all(a != b for a, b in zip(records, records[1:]))
        n = len(records)
        fibres_by_size[n,] += 1
        a = describe(key[:5], soft)
        b = describe(key[5:], soft)
        kind = "+".join(e[0] for e in components(a, b, soft))
        counts[kind,] += 1
        encoded.append((key + b"".join(records)).hex())
    total = sum(shapes.values())
    assert total == sum(v[2] for v in rows if v[0] == i)
    assert total == sum(n * z for (n,), z in fibres_by_size.items())
    if i == 40:
        assert six == twins[1]
        assert len(ref) == sum(n for (*_, twin), n in duals.items() if twin)
    report = dict(profile=i, m=int(slope(profile)[0]), E=e, tight=tight, hard=hard, soft=soft,
                  shares=shares, natural=natural, pairs=total, cores=len(encoded), core_shapes=stats(counts),
                  sizes=stats(fibres_by_size), geometry=stats(shapes), terminals=stats(sites),
                  ends=stats(placement), select=stats(select), routes=stats(locations),
                  near=stats(near), contact=stats(contact), exchange=stats(bridge), projections=stats(projected),
                  projection_images=len(fifth_images), projection_digest=digest(sorted(x.hex() for x in fifth_images)),
                  examples=[[*k, v] for k, v in sorted(examples.items())],
                  fibre_digest=digest(encoded), fibres=encoded)
    if i == 40:
        report.update(six=len(six), common=len(ref), duals=stats(duals), dual_detail=stats(detail))
    return report


def compute(base=RESULTS, progress=False):
    profiles = read_profiles(8, base)
    result = read_result("trees8.json.gz", base)["8"]
    assert result["profiles_digest"] == digest(profiles)
    assert result["match_digest"] == digest(result["matches"])
    bank = defaultdict(list)
    for row in result["matches"]:
        bank[row[0]].append(row)
    check_flip(profiles, bank)
    assert set(bank) == {*NATURAL, *EXTRA, *REFLECTED, 52, 1019, TWO}
    order = (TWO, 40, 41, 36, 113, 15, 35, *EXTRA)
    rows = [r for i in order for r in bank[i]]
    fifth = set()
    for tag, *record in read_result("tree_fibre.json.gz", base)["7"]["matches"]:
        if tag == 6:
            a, b = bytes(record[:5]), bytes(record[5:10])
            fifth.add(min(a, b) + max(a, b))
    assert len(fifth) == 6750
    out = {}
    for tag, group in groupby(expand(rows, profiles), key=lambda q: q[0]):
        if tag == TWO:
            twins = twin_cores(group)
            continue
        item = analyse(tag, profiles[tag], group, rows, twins, fifth, base)
        out[str(tag)] = item
        if progress:
            print(tag, item["pairs"], item["cores"], item["core_shapes"], item["select"],
                  item.get("common", ""), item["contact"], item["near"], item["projections"],
                  item["projection_images"], item["exchange"], flush=True)
    assert len(out) == len(NATURAL + EXTRA)
    count = sum(q["pairs"] for q in out.values())
    assert 2 * count == result["binary"] - 220860 - 29160
    return dict(by_id=out, normalized=count, both=2 * count, source_digest=result["match_digest"],
                reflected=list(zip(NATURAL + EXTRA, REFLECTED)), double_reference=TWO)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = compute(args.out, progress=True)
    name = "single_shapes.json.gz"
    if args.check:
        assert digest(data) == digest(read_result(name, args.out))
    else:
        save_result(name, data, args.out)
    print(data["both"], digest(data), flush=True)
