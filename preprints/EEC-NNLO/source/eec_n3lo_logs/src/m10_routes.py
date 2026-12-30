"""Full-edge routing and cut closure of the wide-angle m=10 candidates."""
import argparse
from collections import Counter
from pathlib import Path
import base64
import hashlib
import os
import struct
import subprocess
import sys
import tempfile

from common import read_result, save_result, digest, ROOT, RESULTS
from theta6_compare import decode
from rings6 import raw_sides
import loops3_match
import planar5
import adjacent

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "m10_routes"


def high(base, f, narrow=False):
    p, q = (36,3) if narrow else (41,6)
    def line(*items):
        print(*items, file=f)
    p8 = read_result("profiles8.json.gz", base)["8"]["profiles"][p]
    trees = read_result("single_shapes.json.gz", base)["by_id"][str(p)]
    assert digest(trees["fibres"]) == trees["fibre_digest"]
    assert trees["shares"] == [[0, 0, 1, 1, 1, 1]]
    line(p, 10, *p8[0], *sum(p8[1], []), *trees["natural"],
         len(trees["fibres"]), trees["pairs"])
    for entry in trees["fibres"]:
        line(entry)
    data = read_result("ring7.json.gz", base)
    b = data["blocks"][q]
    e, lam = data["profiles"][q]
    line(q, 3+b["base"][3], *e, *sum(lam, []), len(b["arms"]),
         len(b["sets"]), len(b["hits"]), b["stats"]["pairs"])
    for arm in b["arms"]:
        line(len(arm), *(x for row in arm for x in (len(row), *row)))
    for ids in b["sets"]:
        line(len(ids), *ids)
    for hit in b["hits"]:
        line(*hit)


def low(base):
    # Label order h,s,A,B,(soft),j. Use the original graph in every family.
    t = read_result("theta6.json.gz", base)
    for i, row in enumerate(t["records"]):
        if not row[29] or 1+2*sum(row[:2])+sum(row[3:8])+row[27] != 10:
            continue
        a = decode(t, i)
        shift = 4 if a["E"][4] else 5
        assert a["E"][9-shift] == 0 and a["c"] == (0, 0, 1, 1)
        g = tuple((v, (p[1],p[0],p[2],p[3],p[shift],p[9-shift]), e)
                  for v, p, e in a["sides"])
        # 21 labels the two hard-near-leaf orbit. Preserve its distinction.
        yield (20 if a["E"][shift] else 21), i, g
    del t
    r = read_result("rings6.json.gz", base)
    for mixed in (False, True):
        for i, row in enumerate(r["insertions" if mixed else "matches"]):
            if row[-1] != 10:
                continue
            p = r["one_ring"][row[0]][0] if mixed else row[0]
            assert p in (0, 8)
            if p == 8:
                continue
            z = raw_sides(r, row, mixed=mixed)
            g = tuple((v, p, tuple((a,b,k) for (a,b),k in zip(e,d,strict=True)))
                      for v, vs, e, p, d in z)
            yield 22 + int(mixed), i, g
    del r
    data = read_result("loops3_matches.json.gz", base)
    for i, (row, ins, tag, m) in enumerate(planar5.cases(data)):
        if m != 10:
            continue
        z = loops3_match.raw_sides(data, row, ins)
        g = tuple((v, (p[1], p[0], *p[2:]), tuple((a,b,-k) for a,b,k in e))
                  for v, vs, e, p in z)
        yield 30+("K","P","opposite","bubble1","triangle1").index(tag), i, g


def near(base):
    for n, virt in [(6,False), (6,True), (5,True)]:
        for i, (key, kind, flag, g) in enumerate(adjacent.generated(base, virt, n)):
            out = []
            for root, vertices, internal, legs in g:
                labels = {v:j for j,v in enumerate(sorted(vertices))}
                out.append((labels[root], [labels[w] for w in legs],
                            [(labels[a],labels[b],-k) for a,b,k in internal]))
            yield 40 + int(virt) + 2*int(n==5), i, tuple(out)



def single_scale(base):
    data = read_result("tree_fibre.json.gz", base)["7"]
    e, z = data["profiles"][6]
    assert e == [0,1,0,0,1,1,0]
    power = [min((e[i]+e[j]+z[i][j] for i in range(7) for j in range(i)
                  if m >> i & 1 and m >> j & 1), default=-1) for m in range(128)]

    def build(tree, extra=None):
        index = {m:i for i,m in enumerate((127,*tree))}
        piv = dict(index)
        edges = []
        if extra:
            tag, m = extra
            if tag == 2:
                piv[m] = 6
                edges.extend(((6,7,2),(6,7,2),(7,index[m],2)))
            else:
                assert tag == 3 and m.bit_count() == 2
                edges.extend(((index[m],6,2),(6,7,2),(7,index[m],2)))
        def parent(u):
            return next((b for b in tree if u != b and u & b == u),127)
        for b in tree:
            edges.append((index[parent(b)], piv[b], power[b]))
        ports = [index[parent(1 << v)] for v in range(7)]
        if extra and tag == 3:
            i,j = [v for v in range(7) if m>>v & 1]
            ports[i], ports[j] = 6,7
        return 0, ports, edges

    idx = 0
    for row in data["matches"]:
        if row[0] != 6:
            continue
        trees = (row[1:6],row[6:11])
        for where, side in enumerate(trees):
            for m in side:
                if power[m] != 2:
                    continue
                for tag in ([2,3] if m.bit_count() == 2 else [2]):
                    g = tuple(build(t,(tag,m) if where == j else None)
                              for j,t in enumerate(trees))
                    yield (73 if m==66 else 72),idx,g
                    idx += 1
    assert idx == 31590


def write_low(base, f):
    from itertools import chain
    for kind, idx, g in chain(low(base), near(base), single_scale(base)):
        (x, p, e), (y, q, a) = g
        n = len(p)
        assert n == len(q) and len(e) + len(a) + n == 20
        v = max([x, *p, *(u for i,j,d in e for u in (i,j))])+1
        payload = [n, v, x, y+v, len(e), *p, *(i+v for i in q),
                   *(h for r in e for h in r),
                   *(h for i,j,d in a for h in (i+v,j+v,d))]
        f.write(struct.pack("<BI",kind,idx))
        f.write(bytes(payload))


def inputs(base, d):
    with (d / "low").open("wb") as f:
        write_low(base, f)
    with (d / "high").open("w",encoding="ascii",newline="\n") as f:
        high(base, f)
        high(base, f, True)

NAMES = {
    8: "single_shapes.41", 7: "ring7.6", 71: "ring7.6near",
    72: "single_scale.wide", 73: "single_scale.near", 74: "ring7.3",
    81: "single_shapes.36", 20: "theta6.soft", 21: "theta6.hard",
    22: "rings6.matches", 23: "rings6.insertions",
    30: "loops3.K", 31: "loops3.P", 32: "loops3.opposite",
    33: "loops3.bubble", 34: "loops3.triangle",
    40: "adjacent.6real", 41: "adjacent.6virtual", 43: "adjacent.5virtual"
}


def program(d):
    exe = d / ("routes.exe" if sys.platform == "win32" else "scan")
    src = Path(__file__).resolve().with_suffix(".cpp")
    env = dict(os.environ, TEMP=str(d), TMP=str(d), TMPDIR=str(d))
    subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++17",
                    str(src), "-o", str(exe)], check=True, cwd=d, env=env)
    with (d / "test.log").open("w",encoding="ascii") as f:
        subprocess.run([str(exe)], cwd=d, check=True, stdout=f)


def classes(data):
    """Canonical graph, selected line, actual cuts and extra connected cuts.

    All vertex indices start at zero. A set bit is on the left. The array
    'graph' preserves both measured edges and both current roots.
    """
    raw = base64.b64decode(data["routes"])
    pos = 0
    def take(n):
        nonlocal pos
        pos += n
        return int.from_bytes(raw[pos-n:pos], "little")
    number = take(4)
    for index in range(number):
        key = raw[pos:pos+54]
        pos += 54
        shape, source, rule, zeros = raw[pos:pos+4]
        pos += 4
        boundary, movable = take(2), take(2)
        rows = []
        for _ in range(take(1)):
            x = take(6)
            rows.append((x & 16383, (x>>14)&127, (x>>21)&2097151,
                         (x>>42)&3, x>>44))
        extra = []
        for _ in range(take(1)):
            y = take(3)
            extra.append((y&16383, 2+((y>>14)&3), y>>16))
        edges = [(*divmod(key[j], 16), key[j+1]) for j in range(18, 54, 2)]
        yield dict(index=index, roles=tuple(key[:14]), roots=tuple(key[14:16]),
                   h=tuple(key[16:18]), near=0, remote=1, edges=edges,
                   shape=("","F","B","T","I+Y")[shape], source=("D","W","W-I")[source],
                   rule=rule, zeros=zeros, boundary=boundary, movable=movable,
                   actual=rows, extra=extra)
    assert pos == len(raw)


def overlaps(data):
    """Rooted oriented graph without orders. Each record gives up to three witnesses."""
    rows = base64.b64decode(data["overlap"])
    for k in range(0,len(rows),94):
        code = rows[k:k+22]
        values = struct.unpack_from("<18i", rows, k+22)
        yield dict(roots=tuple(code[:2]), h=divmod(code[2],16), s=divmod(code[3],16),
                   other=[divmod(x,16) for x in code[4:]], counts=values[:3],
                   types=values[3:6], witnesses=[values[i:i+4] for i in (6,10,14)])


def near_pairs(data):
    return struct.iter_unpack("<6i", base64.b64decode(data["near"]))


def assemble(d):
    tables = {}
    for line in (d/"test.log").read_text(encoding="ascii").splitlines():
        t, *vals = map(int, line.split())
        tables.setdefault(str(t), []).append(vals)
    raw = {name:(d/name).read_bytes() for name in ("routes", "near", "overlap")}
    data = {k:base64.b64encode(x).decode("ascii") for k,x in raw.items()}
    data["sha256"] = {k:hashlib.sha256(x).hexdigest() for k,x in raw.items()}
    data["tables"] = tables
    data["names"] = {str(k):v for k,v in sorted(NAMES.items())}
    bare = dict(tables["100"])
    assert len(raw["overlap"]) == 94*sum(bare[i] for i in (3,5,6,7))
    typed = Counter()
    for row in overlaps(data):
        code = sum(1<<j for j,n in enumerate(row["counts"]) if n)
        typed[code] += 1
    assert typed == {i:bare[i] for i in (3,5,6,7)}
    near = Counter((k,p,c,f) for k,i,c,p,j,f in near_pairs(data))
    assert near == {(k,p,c,f):m for k,p,c,f,m in tables["98"]}
    total = lambda key: sum(row[-1] for row in tables[str(key)])
    assert total(97) == total(94) and total(93) == total(91)
    groups, present, absent = 0, 0, 0
    for graph in classes(data):
        groups += 1
        present += len(graph["actual"])
        absent += len(graph["extra"])
    assert present == total(93) and absent == total(94)
    data["summary"] = dict(routes=groups, stems=total(92), present=present,
                           extra=absent, disconnected=total(95), near=total(98),
                           both=bare[3]+bare[7], common=bare[5]+bare[6]+bare[7])
    return data


def compute(base=RESULTS):
    WORK.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        d = Path(tmp)
        inputs(base,d)
        program(d)
        return assemble(d)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=RESULTS)
    args = cli.parse_args()
    data = compute()
    save_result("m10_routes.json.gz",data,args.out)
    print(data["summary"])
