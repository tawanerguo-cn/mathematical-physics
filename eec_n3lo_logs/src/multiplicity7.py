"""Multiplicity of the moving seven-real angular branches, on the physical cuts."""
import argparse
import os
for _key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[_key]="1"
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from single_virtual import degrees, tables


ACTIONS = [(tuple(pi.index(i)-2 for i in range(2,7)), table+bytes(128)) for pi, table in tables()]


@lru_cache(None)
def first(left):
    # Use the entire stabilizer of the tree in S_5, not the stabilizer of E.
    best = b'\xff'
    keep = []
    for i, (_, table) in enumerate(ACTIONS):
        key = bytes(sorted(left.translate(table)))
        if key < best:
            keep = []
            best = key
        if key == best:
            keep.append(i)
    return best, keep


FALSE = {9:6,10:5,46:6,79:76,80:75,116:76}


def aut_size(profile):
    e,lam=profile
    n=0
    for inv,_ in ACTIONS:
        p=(0,1,*(i+2 for i in inv))
        if [e[j] for j in p]==e and all(lam[i][j]==lam[p[i]][p[j]] for i,j in PAIRS):
            n+=1
    return n


def collect(bank, progress=False):
    records = {}
    sizes={}
    counts = Counter()
    for p, b in enumerate(bank["blocks"]):
        if not b["hits"]:
            continue
        a, beta, w, s, z = b["base"]
        d = degrees(bank["profiles"][p])
        assert w == 1 and z == 0
        arms = [tuple(map(bytes, arm)) for arm in b["arms"]]

        @lru_cache(None)
        def left_image(i, perm):
            t = ACTIONS[perm][1]
            return bytes(v for m,v in sorted((t[m],d[m]) for m in arms[i][0]))

        @lru_cache(None)
        def right_image(j, perm):
            br, ring, q = arms[j]
            table = ACTIONS[perm][1]
            image = sorted((table[m],d[m]) for m in br)
            head = bytes([len(br)]+[m for m,v in image])
            g = ring.translate(table)
            if g[0] > g[-1]:
                g, q = g[::-1], q[::-1]
            return head+g, bytes(v for m,v in image)+q

        @lru_cache(None)
        def shares(c, perm):
            return bytes(c[i] for i in ACTIONS[perm][0])

        for x, y, M, *q in b["hits"]:
            assert q[-1] == 1
            m = 1+2*(a+beta)+s+M
            c = bytes(q[:-1])
            prefix = bytes((m,))
            counts[p,m] += len(b["sets"][x])*len(b["sets"][y])
            for i in b["sets"][x]:
                lk, possible = first(arms[i][0])
                head = prefix+lk
                options = [(perm, left_image(i,perm), shares(c,perm)) for perm in possible]
                for j in b["sets"][y]:
                    best = b'\xff'
                    for perm, ld, cc in options:
                        key, rd = right_image(j,perm)
                        if key < best:
                            best=key
                            values = set()
                            n=0
                        if key == best:
                            n+=1
                            values.add(ld+rd+cc)
                    key = head+best
                    assert 120%n==0 and sizes.setdefault(key,120//n)==120//n
                    code = records.get(key,b'')
                    for val in values:
                        assert len(val)==18
                        for t in range(0,len(code),19):
                            if code[t:t+18]==val:
                                assert code[t+18]==FALSE.get(p,p)
                                break
                        else:
                            assert p not in FALSE
                            code += val+bytes((p,))
                    records[key] = code
        left_image.cache_clear()
        right_image.cache_clear()
        shares.cache_clear()
        if progress:
            print(p,len(records),flush=True)
    assert sum(counts.values()) == 4389720
    expected=sum(n*120//aut_size(bank["profiles"][p]) for (p,m),n in counts.items()
                 if p not in FALSE)
    assert sum(len(v)//19*sizes[k] for k,v in records.items())==expected
    return records, sizes


def insertions(base,bank):
    data=read_result("tree_fibre.json.gz",base)["7"]
    assert digest(data["matches"])==bank["one_scale"]["tree_sha256"]
    records={}
    sizes={}
    raw=0
    for row in data["matches"]:
        p=row[0]
        assert p in (6,76) and row[11:]==[0,0,1,1,1,1]
        d=degrees(data["profiles"][p])
        assert data["profiles"][p]==bank["profiles"][p]
        for side in (0,1):
            tree=bytes(row[1+5*side:6+5*side])
            opt=bytes(row[6-5*side:11-5*side])
            L,ps=first(tree)
            R=b'\xff'
            for i in ps:
                inv,t=ACTIONS[i]
                trial=bytes(sorted(opt.translate(t)))
                if trial<R:R=trial; options=[]
                if trial==R:
                    ld=bytes(d[m] for m in sorted(tree,key=t.__getitem__))
                    rd=bytes(d[m] for m in sorted(opt,key=t.__getitem__))
                    cc=bytes(row[11+j]for j in inv)
                    options.append((t,ld+rd+bytes(3)+cc+bytes((p,))))
            for m in [*opt,127]:
                r=R+bytes((127,))
                slot=min(r.index(t[m]) for t,v in options)
                values=[v for t,v in options if t[m]==r[slot]]
                for kind in range(1+int(m.bit_count()==2)):
                    raw+=1
                    key=bytes((8+d[m],))+L+R+bytes((5+slot,kind))
                    assert 120%len(values)==0
                    assert sizes.setdefault(key,120//len(values))==120//len(values)
                    code=records.get(key,b'')
                    for val in values:
                        if not any(code[j:j+19]==val for j in range(0,len(code),19)):
                            code+=val
                    records[key]=code
    assert raw==bank["one_scale"]["pairs"]==220176
    assert sum(len(v)//19*sizes[k] for k,v in records.items())==raw*30
    return records,sizes


def split(code):
    return [(code[t:t+18], code[t+18]) for t in range(0,len(code),19)]


PAIRS = tuple(combinations(range(7),2))
MASK = [[j for j,(i,k) in enumerate(PAIRS) if m>>i&m>>k&1] for m in range(128)]


@lru_cache(300000)
def eliminate(h,c):
    g = [[0]*7 for i in range(7)]
    for (i,j),w in zip(PAIRS,h):
        g[i][j]=g[j][i]=w
    x = [0,0,*c]
    t = [0]*7
    Q = 0
    for j in range(2,7):
        left = list(range(j+1,7))
        q = max([t[j]] + [g[j][k]-x[k] for k in left])
        Q += q
        power = x[j]+q
        keep = [0,1,*left]
        for k in keep:
            t[k] = max(t[k],t[j]+g[j][k]-power)
        for i,k in combinations(keep,2):
            g[i][k]=g[k][i]=max(g[i][k],g[i][j]+g[j][k]-power)
    return t[0],t[1],Q,Q+g[0][1]


def heights(graph,ray):
    if len(graph)==13:
        fixed=graph[1:11]
        g=()
    else:
        b=graph[6]
        g=graph[7+b:]
        fixed=graph[1:6]+graph[7:7+b]
    h=[0]*21
    for m,v in zip(fixed,ray):
        if v>0:
            for j in MASK[m]:
                if h[j]<v: h[j]=v
    d=ray[len(fixed):13] if g else (ray[graph[11]],)
    M=max(d)
    assert len(d)==len(g)+1
    for i in range(len(g)):
        m=0
        for j in range(i+1,len(d)):
            m|=g[j-1]
            v=d[i]+d[j]-M
            if v>0:
                for q in MASK[m]:
                    if h[q]<v:h[q]=v
    return M,bytes(h) if max(h)<=255 else tuple(h)

def faces(graph,ray):
    M,h=heights(graph,ray)
    c=ray[13:]
    return M,-min(c),*eliminate(h,c)


def feasible(graph,rays,weights):
    r = bytes(map(sum,zip(*rays)))
    need = tuple(map(sum,zip(*weights)))
    return faces(graph,r)==need


def max_cones(graph,rows,bank):
    vals=[v for v,p in rows]
    weights=[faces(graph,v) for v in vals]
    for (v,p),(M,R,a,b,Q,W) in zip(rows,weights):
        assert bank["profiles"][p][0][:2]==[a,b]
        assert W-Q-a-b==1 and R==0 and 1+2*(a+b)+sum(v[13:])+Q+M==graph[0]
    group=[(i,) for i in range(len(rows))]
    allgroups=[group]
    while group:
        safe=[]
        for ids in group:
            for i in range(ids[-1]+1,len(rows)):
                sub=(*ids,i)
                if feasible(graph,[vals[j] for j in sub],[weights[j] for j in sub]):
                    safe.append(sub)
        if safe:
            allgroups.append(safe)
        group=safe
    return allgroups


def table(hist):
    return [[*k, n] for k,n in sorted(hist.items())]


def marks(p):
    return 3 if p==133 else (2 if p<70 else 1)


def scan(records, sizes, bank, progress=False):
    from multiplicity7_tangent import direct, field, rank_pair, vrank
    raw=Counter()
    weighted=Counter()
    shared=Counter()
    widths=Counter()
    types=Counter()
    constraints=Counter()
    tangents=Counter()
    counts=Counter()
    reps={}
    checks=[]
    n=0
    for g,code in records.items():
        m=g[0]
        size=sizes[g]
        k=len(code)//19
        raw[m,k]+=1
        weighted[m,k]+=size
        if k==1:
            widths[m,1,1]+=1
            continue
        values=sorted(split(code))
        assert len({v[:13] for v,p in values})==k
        header=g+bytes((size,))
        checks.append((header+b''.join(v+bytes((p,))for v,p in values)).hex())
        normal=[]
        for ray,p in values:
            normal.append([1,*ray[:13],*bank["profiles"][p][0][:2]])
        for tri in combinations(normal,3):
            assert field()(list(tri)).rank()==3
        combos=max_cones(g,values,bank)
        largest=1
        for r,group in enumerate(combos[1:],2):
            for ids in group:
                rank=field()([list(values[i][0]) for i in ids]).rank()
                largest=max(largest,rank)
                shared[m,r,rank]+=1
                ray=bytes(map(sum,zip(*(values[i][0] for i in ids))))
                dim,gain=rank_pair(g,ray)
                assert gain==1 and dim>rank
                constraints[m,r,dim]+=1
        widths[m,len(combos),largest]+=1
        for (i,p),(j,q) in combinations(values,2):
            n+=1
            a,b=sorted((marks(p),marks(q)))
            types[m,a,b]+=1
            if progress and n%25000==0:
                print("tested",n,"pairs",flush=True)
            for sign in (1,-1):
                used=0
                for direction in direct(g,i,j,sign):
                    dim,gain=vrank(g,i,direction)
                    assert gain==1 and dim>=3, (list(g),list(i),list(j),sign,direction,dim,gain)
                    tangents[m,sign,dim]+=1
                    reps.setdefault((m,a,b,sign),[list(g),list(i),list(j),list(direction),dim])
                    used+=1
                counts[m,sign,used]+=1
    assert n==sum(v*k*(k-1)//2 for (m,k),v in raw.items())
    assert n==178100 or n==2037
    return dict(groups=len(records), labelled_groups=sum(sizes.values()),
                labelled_rays=sum(k*z for (m,k),z in weighted.items()),
                pairs=n, raw=table(raw), labelled=table(weighted), pairs_by_mark=table(types),
                common=table(shared), cone_width=table(widths), common_face_dim=table(constraints),
                test_counts=table(counts), vertex_dim=table(tangents),
                examples=[[*k,*v] for k,v in sorted(reps.items())],
                nonunique=sorted(checks))


def compute(base=RESULTS,progress=False):
    bank=read_result("ring7.json.gz",base)
    result=dict(input=digest(bank),tree_input=bank["one_scale"]["tree_sha256"])
    for key in ("insertions","true"):
        if progress:print(key,flush=True)
        v,sizes=insertions(base,bank) if key=="insertions" else collect(bank,progress)
        obj=scan(v,sizes,bank,progress)
        if progress:
            print(key,obj["groups"],obj["pairs"],obj["test_counts"],flush=True)
        result[key]=obj
        del v,sizes
    return result


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base",type=Path,default=RESULTS)
    cli.add_argument("--out",type=Path,default=RESULTS)
    cli.add_argument("--check",action="store_true")
    args=cli.parse_args()
    name="multiplicity7.json.gz"
    data=compute(args.base,True)
    if args.check:
        assert digest(read_result(name,args.out))==digest(data)
    else:
        save_result(name,data,args.out)
    print(name,digest(data))
