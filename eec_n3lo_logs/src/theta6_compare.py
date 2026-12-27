"""Bidirectional six-leg theta comparisons with the deep Y and double-marker templates."""
import argparse
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path
from common import RESULTS, read_result, save_result, freeze, digest
from theta6 import read_record, slope
import deep_y
import double_routes
import extra_routes


ID = tuple(range(6))
SWAP = (1, 0, 2, 3, 4, 5)
SHIFT = (0, 1, 2, 3, 5, 4)
PDEEP = (ID, (0, 1, 3, 2, 4, 5))
ALL = [(a, 1-a, *q) for a in (0, 1) for q in permutations(range(2, 6))]


def decode(data, index):
    """Recover two independently weighted graphs from one stored row.

    A side is (root, at, edges). at[i] is the vertex attached to cut label i.
    An internal edge is (first vertex, second vertex, length order).
    """
    row, top, mult, left, right = read_record(data["records"][index])
    assert left and right and left == right and len(left) == 1
    paths = data["arms"][str(row[8])]
    S = sum(row[3:8])
    energy = data["energies"][left[0]]
    assert row[2] == energy[-1] == 1

    def side(attach, theta):
        groups = {}
        whole = 0
        edges = []
        nodes = {}
        if theta:
            count, pos = 2, 9
            for path in paths:
                vertex = 0
                for g in path:
                    edges.append((vertex, count, row[pos]))
                    pos += 1
                    vertex = count
                    count += 1
                    assert g not in groups
                    groups[g] = vertex
                    whole |= g
                edges.append((vertex, 1, row[pos]))
                pos += 1
            assert not any(row[pos:19])
            nodes[whole] = groups.pop(0)
        else:
            count = 0
        weights = dict(divmod(m, 256) for m in attach if m)
        assert len(weights) == sum(bool(m) for m in attach)
        if theta and whole != 63:
            assert whole in weights
        for mask in (63, *weights):
            if mask not in nodes:
                nodes[mask] = count
                count += 1

        def parent(child):
            if child in groups:
                return groups[child]
            larger = [m for m in nodes if m != child and child & m == child]
            return nodes[min(larger, key=int.bit_count)]

        for mask, value in weights.items():
            edges.append((nodes[mask], parent(mask), value))
        at = tuple(parent(1 << i) for i in range(6))
        root = nodes[63]
        degrees = Counter(v for e in edges for v in e[:2])
        degrees.update(at)
        assert set(degrees) == set(range(count))
        assert all(degrees[i] == 3-int(i == root) for i in degrees)
        assert len(edges) == count-1+2*theta
        return root, at, tuple(edges)

    sides = (side(row[19:23], False), side(row[23:27], True))
    return dict(sides=sides, c=tuple(row[4:8]), E=tuple(row[:2]+energy[:4]),
                S=S, top=top, m=slope(row, top)[0], multiplicity=mult)


def permute(record, mapping):
    """Change the labels on a recovered record. mapping[old] is the new position."""
    inv = tuple(mapping.index(j) for j in range(6))
    out = dict(record)
    out["E"] = tuple(record["E"][i] for i in inv)
    out["c"] = tuple(record["c"][i-2] for i in inv[2:])
    out["sides"] = tuple((r, tuple(at[i] for i in inv), edges) for r, at, edges in record["sides"])
    return out


def key(sides, p=ID):
    return tuple(sorted(extra_routes.six_side(side, p) for side in sides))


def labelled(data, index):
    """All inequivalent label assignments, preserving individual parallel edges."""
    record = decode(data, index)
    seen = set()
    for p in ALL:
        z = permute(record, p)
        signature = (z["c"], z["E"], key(z["sides"]))
        if signature not in seen:
            seen.add(signature)
            yield z
    assert len(seen) == record["multiplicity"]


def canonical(sides, group):
    return min(key(sides, p) for p in group)


def deep_table():
    # The fixed order in deep_y.cuts is s,h,A,B,r,j. Put the soft spectator last.
    table = defaultdict(list)
    for i, (host, left, right) in enumerate(deep_y.templates()):
        word, sides, c = next(deep_y.cuts(deep_y.graph(host, left, right)))
        assert word == "LLL" and c == [0, 0, 1, 1]
        sides = extra_routes.side_descriptors(sides)
        align = tuple(tuple(q[i] for i in SHIFT) for q in PDEEP)
        table[canonical(sides, align)].append(["Y", i, host, list(left), list(right)])
    assert len(table) == 1215
    return table


def double_table(base):
    styles = {double_routes.code(s): s for s in double_routes.styles()}
    table = defaultdict(list)
    for tag, name in (("D", "double_routes"), ("S", "shared_routes")):
        data = read_result(name+".json.gz", base)
        for i, (slots, place, left, right, words) in enumerate(data["labels"]):
            use = {w for w, j in words if data["witnesses"][j]["n"] == 6}
            if not use:
                continue
            graph = double_routes.graph(styles[slots], place, left, right)
            for word, sides, c, _ in double_routes.cuts(graph):
                if word not in use:
                    continue
                use.remove(word)
                assert c == [0, 0, 1, 1]
                lab = extra_routes.six_key(extra_routes.side_descriptors(sides))
                table[lab].append([tag, i, word])
            assert not use
    assert len(table) == 3789 and sum(map(len, table.values())) == 3915
    new = defaultdict(list)
    for i, (style, site, _, _, records, ys) in enumerate(read_result("extra_routes_rank.json.gz", base)):
        for j, (place, left, right, word, ref, saved) in enumerate(records):
            if len(ys[ref]) != 6:
                continue
            graph = extra_routes.graph(style, site, place, left, right)
            sides, c = next((s, c) for w, s, c, _ in extra_routes.cuts(graph) if w == word)
            assert c == [0, 0, 1, 1] and not any(extra_routes.defects(style, site, word))
            sides = extra_routes.side_descriptors(sides)
            assert sides == freeze(saved)
            new[extra_routes.six_key(sides)].append([style, i, j, word])
    assert len(new) == 3339 and sum(map(len, new.values())) == 3780
    assert table.keys().isdisjoint(new)
    table.update(new)
    return table


def targets(data):
    targets = {"deep": {}, "double": {}}
    for i, row in enumerate(data["records"]):
        if not row[29] or not (row[1] or slope(row, row[27])[0] == 14):
            continue
        z = decode(data, i)
        assert z["c"] == (0, 0, 1, 1)
        if z["m"] == 14:
            if z["E"][4]:
                z = permute(z, SHIFT)
            assert z["E"] == (1, 0, 0, 0, 0, 1) and (z["S"], z["top"]) == (3, 8)
            name, group, maps = "deep", PDEEP, [ID]
        else:
            assert z["m"] == 11 and z["E"] == (1, 1, 0, 0, 0, 0) and (z["S"], z["top"]) == (2, 4)
            name, group, maps = "double", extra_routes.P6, [ID, SWAP]
        seen = {}
        for j, p in enumerate(maps):
            s = permute(z, p)["sides"]
            orbit = {key(s, q) for q in group}
            seen.setdefault(min(orbit), (j, len(orbit)))
        multiplier = len(ALL)//(len(group)*len(maps))
        assert sum(v[1] for v in seen.values())*multiplier == row[28]
        for lab, (j, size) in seen.items():
            assert lab not in targets[name]
            targets[name][lab] = (i, j, size*multiplier)
    return targets


def compare(actual, source):
    keys = sorted(actual.keys() & source.keys(), key=actual.get)
    groups = defaultdict(Counter)
    rows = []
    for lab in keys:
        i, swap, size = actual[lab]
        refs = source[lab]
        tags = {ref[0] for ref in refs}
        assert len(tags) == 1
        tag = next(iter(tags))
        groups[tag].update(rows=1, labelled=size, templates=len(refs))
        rows.append([i, swap, size, refs])
    missing = [list(actual[lab]) for lab in actual.keys()-source.keys()]
    outside = [source[lab] for lab in source.keys()-actual.keys()]
    return dict(records=rows, extra=sorted(missing), absent=sorted(outside),
                counts={k: dict(v) for k, v in sorted(groups.items())},
                actual=len(actual), source=len(source),
                labelled=sum(q[2] for q in actual.values()), canonical_digest=digest(sorted(keys)))


def compute(base=RESULTS):
    data = read_result("theta6.json.gz", base)
    dst = targets(data)
    print("weighted graph classes", {k: len(v) for k, v in dst.items()}, flush=True)
    out = dict(deep=compare(dst["deep"], deep_table()),
               double=compare(dst["double"], double_table(base)))
    for title, x in out.items():
        print(title, x["counts"], x["labelled"], "extra", len(x["extra"]),
              "absent", len(x["absent"]), flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    obj = compute(args.base)
    save_result("theta6_compare.json.gz", obj, args.out)
    print("saved", args.out / "theta6_compare.json.gz", digest(obj))

