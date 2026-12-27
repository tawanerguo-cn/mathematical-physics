"""Order six, slope eight. Compare the original cut graphs in both directions."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import os

for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"

from common import RESULTS, digest, freeze, read_result, save_result

# Z, U_N, U_A, U_B. The soft marked edge runs from P to W.
WORDS = {
    "D+": "LLRR RLRL LRRL LLRL RLRR RRRL RRRR",
    "D-": "LLRR RLRL LRRL LLRL RLRR RRRL RRRR",
    "W-A": "LLRR RLLR RLRL LRRL RRLL LLRL RLRR RRLR RRRL RRRR",
    "W-N": "RLLR RLRL RRLL RLRR RRLR RRRL RRRR",
}


def parts(seq,k):
    """Ordered partitions into nonempty blocks."""
    if k==1:
        yield (seq,)
        return
    for i in range(1,len(seq)-k+2):
        for p in combinations(seq,i):
            for tail in parts("".join(x for x in seq if x not in p),k-1):
                yield ("".join(p),*tail)


@cache
def cores(seq,loop):
    """Binary and ring vertices carry their hard leaf set."""
    if len(seq)==1:
        return () if loop else (seq,)
    ans=[]
    for x,y in parts(seq,2):
        if x>y:
            continue
        for a in range(loop+1):
            for l,r in product(cores(x,a),cores(y,loop-a)):
                ans.append(("B",seq,l,r))
    if loop and seq!="hj":
        for k in range(1,len(seq)+1):
            for groups in parts(seq,k):
                if groups[0]>groups[-1]:
                    continue
                for trees in product(*(cores(g,0) for g in groups)):
                    ans.append(("R",seq,*trees))
    assert len(set(ans))==len(ans)
    return tuple(ans)


def hard_pairs(real,ns):
    a,b=("abcn","abchj") if real else ("abn","abhj")
    for i in range(2-real):
        for x,y in product(cores(a,i),cores(b,1-real-i)):
            yield (x,y) if ns=="L" else (y,x)


def decorations(kind,place,word):
    z,ns,a,b=word
    colors=dict(P="L",W="R",n=ns,Z=z,a=a,b=b)
    paths={
        "a":{"D+":"Wa","D-":"aW"}.get(kind,"a"),
        "b":"b","c":"",
        "h":"n" if place=="h" else "",
        "j":("nP" if ns=="L" else "Pn") if place=="j" else "P",
    }
    soft=["Zb"]
    soft+=["ZW","Wa"] if kind=="W-A" else ["Za"]
    soft+=["nW","WZ"] if kind=="W-N" else ["nZ"]
    return colors,paths,soft


@cache
def arm(tree,side,kind,place,word):
    """A hard core plus its half of the pinned soft graph. Vertex names are local."""
    colors,paths,soft=decorations(kind,place,word)
    end={}
    edges=[]
    nodes={x:i for i,x in enumerate(x for x in colors if colors[x]==side)}
    size=len(nodes)

    def vertex():
        nonlocal size
        size+=1
        return size-1

    def grow(t,parent):
        if t=="n":
            if place=="N":
                edges.append((parent,nodes["n"],1))
                parent=nodes["n"]
            t=("B","hj","h","j")
        if isinstance(t,str):
            assert t not in end
            end[t]=parent
            return
        op,labels,*children=t
        v=vertex()
        if parent is not None:
            edges.append((parent,v,int(labels=="hj")))
        if op=="R":
            last=v
            for child in children:
                u=vertex()
                edges.append((last,u,0))
                grow(child,u)
                last=u
            edges.append((last,v,0))
        else:
            for child in children:
                grow(child,v)
        return v

    root=grow(tree,None)
    ports=[nodes["P" if side=="L" else "W"]]
    for label in ("habcj" if "c" in end else "habj"):
        path=paths[label]
        assert "".join(colors[v] for v in path) in ("","L","R","LL","LR","RR")
        prev=end[label]
        for v in (path if side=="L" else path[::-1]):
            if colors[v]!=side:
                continue
            edges.append((prev,nodes[v],2 if v=="P" else 1))
            prev=nodes[v]
        ports.append(prev)
    for u,v in soft:
        if colors[u]==colors[v]:
            if colors[u]==side:
                edges.append((nodes[u],nodes[v],2))
        else:
            ports.append(nodes[u if colors[u]==side else v])
    degree=Counter(ports)
    degree.update(v for x,y,_ in edges for v in (x,y))
    assert all(degree[v]==3-(v==root) for v in range(size))
    return root,tuple(ports),tuple(edges)


@cache
def canonical(root,at,edges):
    """Minimize all remaining ties after equivariant colour refinement."""
    n=1+max(root,*at,*(i for x,y,d in edges for i in (x,y)))
    colors=[0]*n
    colors[root]=1<<len(at)
    for i,a in enumerate(at):
        colors[a]|=1<<i
    adj=[[] for _ in colors]
    for x,y,d in edges:
        adj[x].append((y,d))
        adj[y].append((x,d))
    while True:
        labels=[(colors[i],tuple(sorted((colors[j],d) for j,d in row))) for i,row in enumerate(adj)]
        by={m:i for i,m in enumerate(sorted(set(labels)))}
        new=[by[m] for m in labels]
        if new==colors:
            break
        colors=new
    groups=[tuple(i for i,a in enumerate(colors) if a==k) for k in range(len(by))]
    best=None
    ties=0
    for order in product(*(permutations(g) for g in groups)):
        inv={x:i for i,x in enumerate(sum(order,()))}
        e=sorted((min(inv[x],inv[y]),max(inv[x],inv[y]),d) for x,y,d in edges)
        key=bytes([len(at),len(e),inv[root],*(inv[i] for i in at),*(a for edge in e for a in edge)])
        if best is None or key<best:
            best=key
            ties=0
        ties+=key==best
    assert ties==1, (root,at,edges,ties)
    return best


@cache
def key(side,order):
    r,at,e=side
    return canonical(r,tuple(at[i] for i in order),e)


def pair(a,b):
    return a+b if a<b else b+a


@cache
def role_orders(kind,real,u):
    """Positions s,h,a,b,(c),j and u pure soft lines."""
    j=4+real
    return tuple((0,1,*p,j,*q) for p in permutations(range(2,j))
                 if kind!="W-N" or p.index(2)<p.index(3)
                 for q in permutations(range(j+1,j+1+u)))


@cache
def height(side):
    """Tropical Green elimination, including the diagonal."""
    from tree_routes import Val
    from local_rank import external
    root,at,e=side
    n=len(at)
    vertices={x for a,b,d in e for x in (a,b)}
    lengths=[(a,b,Val(-d)) for a,b,d in e]
    det,y=external(Val(0),[(root,vertices,lengths,at+at)],2*n)
    return -det.v,tuple(tuple(-t.v if t else -99 for t in row[n:]) for row in y[:n])


@cache
def check_y(real,left,right):
    l,x=left
    r,y=right
    n=len(x)
    j,u=4+real,n-5-real
    assert l+r==2*(2-u)
    e=(1,0)+(0,)*(j-1)+(1,)*u
    c=(0,)*(j-2)+(1,)*(1+u)
    g=tuple(tuple(max(i,k,0) for i,k in zip(a,b)) for a,b in zip(x,y))
    for one in (x,y):
        assert [max([0,*(one[t][i]-c[i-2] for i in range(2,n))])
                for t in (0,1)]==[1,0]
    d=[c[i-2]+max([0,*(g[i][k]-c[k-2] for k in range(2,n))]) for i in range(2,n)]
    assert d==[1,1]+[0]*real+[2]*(1+u),d
    assert g[0][1]<=1 and g[0][j]==2 and g[1][j]==1
    assert all(g[a][b]==0 for a,b in combinations(range(2,j+1),2))
    assert all(g[0][i]<=1+c[i-2] and g[1][i]<=c[i-2] for i in range(2,n))
    soft=set(range(j+1,n))
    assert all(g[t][i]<=1 for t in soft for i in range(2,j+1))
    assert all(g[t][i]<=2 for t,i in combinations(soft,2))
    seen=set(range(2,j))
    for _ in soft:
        seen.update(t for t in soft-seen if any(g[t][i]==1+c[i-2] for i in seen))
    assert soft<=seen
    # Both substitutions of §65, now with arbitrary N.
    for lab in (False,True):
        a=e if lab else e[:2]+c
        h=list(map(list,g))
        t=[0]*n
        pivots=[]
        for k in range(2,n):
            keep=[0,1,*range(k+1,n)]
            use=keep if lab else keep[2:]
            v=a[k]+max([t[k],*(h[k][i]-a[i] for i in use)])
            pivots.append((k,v,t[k],h[k][:]))
            for i in keep:
                t[i]=max(t[i],t[k]+h[k][i]-v)
            for i,i2 in combinations(keep,2):
                h[i][i2]=h[i2][i]=max(h[i][i2],h[k][i]+h[k][i2]-v)
        back=list(a)
        for k,v,t0,row in reversed(pivots):
            use=list(range(k+1,n)) if lab else [0,1,*range(k+1,n)]
            back[k]=v-max([t0,*(row[i]-back[i] for i in use)])
        assert tuple(back)==(e[:2]+c if lab else e)
        assert sum(p[1] for p in pivots)==1+2*u
    return g


def prediction(real,u):
    dest,profiles=set(),Counter()
    stats=Counter()
    for kind,words in WORDS.items():
        for word in words.split():
            colors,_,soft=decorations(kind,"h",word)
            if sum(colors[i]!=colors[k] for i,k in soft)!=u:
                continue
            for place in "hjN":
                for x,y in hard_pairs(real,word[1]):
                    a=arm(x,"L",kind,place,word)
                    b=arm(y,"R",kind,place,word)
                    profiles[check_y(real,height(a),height(b))]+=1
                    for pi in role_orders(kind,real,u):
                        k=pair(key(a,pi),key(b,pi))
                        assert k not in dest
                        dest.add(k)
                        stats[kind]+=1
    return dest,profiles,dict(stats)


def raw5(base=RESULTS):
    import loops3_match
    from planar5 import cases, SOURCE
    bank=read_result(SOURCE,base)
    for row,addition,label,m in cases(bank):
        if m!=8:
            continue
        arms=loops3_match.raw_sides(bank,row,addition)
        yield label,pair(*(canonical(root,tuple(at),tuple((i,j,-d) for i,j,d in e))
                           for root,_,e,at in arms))


def raw6t(real,base=RESULTS):
    from theta6_compare import decode
    from theta6 import slope
    bank=read_result("theta6.json.gz",base)
    for idx,(p,row) in enumerate(zip(bank["external_id"],bank["records"],strict=True)):
        if slope(row,row[27])[0]!=8:
            continue
        assert p in (0,3)
        if (p==0)!=bool(real):
            continue
        z=decode(bank,idx)
        assert z["c"]==(0,0,0,1) if real else z["c"]==(0,0,1,1)
        assert z["E"][:4]==(1,0,0,0)
        if real:
            assert z["E"][4:]==(0,0)
            group=((0,1,*pi,5) for pi in permutations(range(2,5)))
            factor=8
        else:
            i=z["E"].index(1,4)
            group=((0,1,*pi,9-i,i) for pi in permutations(range(2,4)))
            factor=24
        orbit={pair(*(key(side,pi) for side in z["sides"])) for pi in group}
        assert len(orbit)*factor==z["multiplicity"]
        for item in sorted(orbit):
            yield "theta"+str(p)+"-"+str(len(orbit)),item


def raw6r(base=RESULTS):
    import rings6
    bank=read_result("rings6.json.gz",base)
    for field in ("matches","insertions"):
        for rec in bank[field]:
            if rec[-1]!=8:
                continue
            mixed=field=="insertions"
            row=bank["one_ring"][rec[0]] if mixed else rec
            p=row[0]
            assert p in (0,8) and row[4:9]==[0,0,1,1,1]
            pi=(0,1,2,3,5,4) if p==8 else (1,0,2,3,5,4)
            arms=rings6.raw_sides(bank,rec,mixed=mixed)
            out=[]
            for root,vs,edges,at,q in arms:
                side=(root,at,tuple((i,j,d) for (i,j),d in zip(edges,q,strict=True)))
                out.append(key(side,pi))
            yield field+"-"+str(p),pair(*out)


@cache
def tree_or_ring(p,tree,ring=(),powers=(),extra=None):
    """Rebuild the rooted tree of branches with one optional ring or insertion."""
    d,pi=p
    n=len(pi)
    full=(1<<n)-1
    mask,kind=extra if extra else (-1,0)
    vertices={m:i for i,m in enumerate((full,*tree))}
    size=len(vertices)
    edges=[]
    groups={}
    if kind==3:
        ring=tuple(1<<i for i in range(n) if mask>>i&1)
        assert len(ring)==2 and d[mask]==0
        powers=(0,0,0)
    if ring:
        old=vertices[sum(ring)]
        for g,t in zip(ring,powers[:-1],strict=True):
            groups[g]=size
            edges.append((old,size,t))
            old=size
            size+=1
        edges.append((old,vertices[sum(ring)],powers[-1]))

    def up(m):
        if m in groups:
            return groups[m]
        parent=min((x for x in vertices if x!=m and x&m==m),key=int.bit_count)
        return vertices[parent]

    root=0
    for m in tree:
        a=up(m)
        if m==mask and kind==2:
            edges.extend([(a,size,0),(size,size+1,0),(size,size+1,0)])
            a=size+1
            size+=2
        edges.append((a,vertices[m],d[m]))
    if kind==2 and mask==full:
        edges.extend([(size,size+1,0),(size,size+1,0),(size+1,0,0)])
        root=size
    return canonical(root,tuple(up(1<<i) for i in pi),tuple(edges))


def tree_profile(profile,real):
    e,lam=profile
    n=len(e)
    s=e[:2].index(1)
    pi=(s,1-s,*range(2,4+real),n-1,*range(4+real,n-1))
    assert tuple(e[i] for i in pi)==(1,)+(0,)*(4+real)+(1,)*(n-5-real)
    assert all(lam[i][j]==int(i in (0,1,n-1) and j in (0,1,n-1))
               for i,j in combinations(range(n),2))
    d=tuple(min((e[i]+e[j]+lam[i][j] for i,j in combinations(range(n),2)
                 if m>>i&m>>j&1),default=-1) for m in range(1<<n))
    return d,pi


def raw7(real,flip=0,base=RESULTS):
    from ring7 import expand
    bank=read_result("ring7.json.gz",base)
    p=(1 if real else 6)+70*flip
    profile=tree_profile(bank["profiles"][p],real)
    for tree,(bridges,ring,d),point in expand(bank["blocks"][p]):
        if max(d)!=2*real:
            continue
        assert point==[0]*(2+real)+[1]*(4-real)
        a=tree_or_ring(profile,tuple(tree))
        b=tree_or_ring(profile,tuple(bridges),tuple(ring),tuple(d))
        yield "ring"+str(p),pair(a,b)
    if real:
        return
    for p,*values in read_result("tree_fibre.json.gz",base)["7"]["matches"]:
        if p!=6+70*flip:
            continue
        assert values[10:]==[0,0,1,1,1,1]
        left,right=tuple(values[:5]),tuple(values[5:10])
        for x,y in ((left,right),(right,left)):
            a=tree_or_ring(profile,x)
            for m in (*y,127):
                if profile[0][m]:
                    continue
                for kind in ((2,3) if m.bit_count()==2 else (2,)):
                    b=tree_or_ring(profile,y,extra=(m,kind))
                    yield ("root" if m==127 else "block"+str(kind)),pair(a,b)


def raw8(base=RESULTS):
    from single_shapes import swap,unpack
    bank=read_result("single_shapes.json.gz",base)["by_id"]["15"]
    profiles=read_result("profiles8.json.gz",base)["8"]["profiles"]
    full=read_result("trees8.json.gz",base)["8"]
    rows={}
    for r in full["matches"]:
        rows.setdefault(r[0],[]).append(r)
    trans=swap(1,2)
    order=(1,0,2,3,4,5,6,7)
    e,h=profiles[15]
    assert profiles[982]==[[e[i] for i in order],[[h[i][j] for j in order] for i in order]]
    offsets=[(i,j) for i in range(8) for j in range(i)]
    bit=[1<<offsets.index(tuple(sorted((order[i],order[j]),reverse=True))) for i,j in offsets]
    expected=[]
    for r in rows[15]:
        used=sum(m for j,m in enumerate(bit) if r[3]>>j&1)
        expected.append([982,*r[1:3],used,*r[4:11],*sorted(trans[z] for z in r[11:])])
    assert sorted(expected)==sorted(rows[982])
    assert full["match_digest"]==read_result("single_shapes.json.gz",base)["source_digest"]
    p=tree_profile(profiles[15],1)
    assert bank["shares"]==[[0,0,0,1,1,1]]
    for block in bank["fibres"]:
        for a,b,c in unpack(block,bank["shares"]):
            yield "trees15",pair(tree_or_ring(p,a),tree_or_ring(p,b))


def streams(real,u,base=RESULTS):
    n=5+real+u
    if n==5:
        yield from raw5(base)
    elif n==6:
        yield from raw6t(real,base)
        if not real:
            yield from raw6r(base)
    elif n==7:
        yield from raw7(real,base=base)
    else:
        yield from raw8(base)


def compare(real,u,dest,base=RESULTS):
    counts=Counter()
    if 5+real+u==7:
        other=dest.copy()
        for name,item in raw7(real,1,base):
            other.remove(item)
        assert not other
    extra=set()
    for name,item in streams(real,u,base):
        counts[name]+=1
        if name in ("matches-0","insertions-0"):
            assert item in dest and item not in extra
            extra.add(item)
        elif name in ("matches-8","insertions-8"):
            extra.remove(item)
            dest.remove(item)
        else:
            assert item in dest,(name,item.hex())
            dest.remove(item)
    assert not extra and not dest,(len(extra),len(dest),counts)
    return dict(sorted(counts.items()))


def lookup(real,u,index):
    """Invert a source stream item, retaining the original hard cores for both orientations."""
    from itertools import islice
    label,target=next(islice(streams(real,u),index,None))
    for kind,words in WORDS.items():
        for word in words.split():
            colors,_,soft=decorations(kind,"h",word)
            if sum(colors[i]!=colors[k] for i,k in soft)!=u:
                continue
            for place in "hjN":
                for x,y in hard_pairs(real,word[1]):
                    a=arm(x,"L",kind,place,word)
                    b=arm(y,"R",kind,place,word)
                    for pi in role_orders(kind,real,u):
                        ka,kb=key(a,pi),key(b,pi)
                        if pair(ka,kb)!=target:
                            continue
                        colors,paths,soft=decorations(kind,place,word)
                        plus=[q for q in words.split() if q[1]==word[1]]
                        minus=[q.translate(str.maketrans("LR","RL")) for q in words.split()
                               if q[1]!=word[1]] if kind.startswith("W") else []
                        return dict(source=label,ordinal=index,real=real,u=u,signature=target.hex(),
                                    kind=kind,place=place,word=word,cores=[x,y],ports=pi,
                                    side_graphs=[a,b],canonical_L_first=ka<kb,
                                    marked_s="PW",paths=paths,soft=soft,colors=colors,
                                    positive=plus,negative=minus)
    raise AssertionError((real,u,index,label))


def support(g,real,u):
    """Project the five leading supports onto unmarked shares (§35.1)."""
    from witness5 import forests
    r=len(g)-2
    c=(0,)*(2+real)+(1,)*(1+u)
    e=tuple(tuple(int(i==j) for i in range(r)) for j in range(r))

    def winners(terms,target):
        assert max(t for t,v in terms)==target
        return tuple(sorted({v for t,v in terms if t==target}))

    t=[winners([(0,(0,)*r)]+[(g[j][i+2]-c[i],e[i]) for i in range(r)],1-j)
       for j in (0,1)]
    D,W=[],[]
    for f,roots,d in forests(r):
        value=sum(g[i+2][k+2]-c[k] for i,k in enumerate(f) if k!=-1)
        if value>=u:
            D.append((value,d))
        if value+g[0][1]>=u+2:
            W.append((value+g[0][1],d))
        for i,k in enumerate(roots):
            weight=value+g[1][i+2]+g[0][k+2]-c[i]
            if weight>=u+2:
                W.append((weight,tuple(q+(j==i) for j,q in enumerate(d))))
    return e[:2+real],*t,winners(D,u),winners(W,u+2)


def witness(profiles,real,u,saved):
    from witness5 import solve,verify,matrix
    from common import flint_imports
    flint=flint_imports()
    grouped=Counter()
    for g,k in profiles.items():
        g=tuple(tuple(value if value>0 else -99 for value in row) for row in g)
        grouped[support(g,real,u)]+=k
    rows=[]
    for idx,(s,n) in enumerate(sorted(grouped.items())):
        if saved is None:
            w=solve(s)
        else:
            assert freeze(saved[idx]["supports"])==s
            w=list(map(Fraction,saved[idx]["weights"]))
        assert w is not None
        R,A,B,D,W=verify(s,w)
        mat=matrix(s)
        assert flint.fmpz_mat(list(map(list,mat))).rank()==len(mat)
        m=3+real+u
        clearance=m*D+A+B+(m+1)*W
        assert clearance<12
        rows.append(dict(supports=s,weights=list(map(str,w)),templates=n,
                         used=str(clearance),slack=str(min(min(w),R-W,R+A-1,R+B-1))))
    return rows


def compute(saved=None, base=RESULTS):
    import hashlib
    from math import factorial
    counts={}
    for seq,loop,n in (("abcn",0,15),("abchj",0,105),("abn",0,3),("abhj",0,15),
                       ("abn",1,15),("abhj",1,126)):
        assert len(cores(seq,loop))==n
        counts[seq+"-"+str(loop)]=n
    report={}
    for real in (0,1):
        for u in range(3):
            n=5+real+u
            name=("real" if real else "virtual")+str(n)
            dest,profiles,by_kind=prediction(real,u)
            size=len(dest)
            assert size==(3*1575 if real else 603)*3*(7,23,50)[u]
            copies=2*factorial(n-2)//(factorial(2+real)*factorial(u))
            checksum=hashlib.sha256()
            for item in sorted(dest):
                checksum.update(item)
            actual=compare(real,u,dest,base)
            saved_rows=saved["records"][name]["witnesses"] if saved else None
            rows=witness(profiles,real,u,saved_rows)
            assert len(rows)==(2,4,8)[u]
            report[name]=dict(size=size,by_kind=by_kind,labellings=copies,
                              expanded=copies*size,by_source=actual,
                              sha256=checksum.hexdigest(),heights=len(profiles),
                              witnesses=rows)
            print(name,size,actual,flush=True)
            for fn in (canonical,key,arm,height,tree_or_ring,check_y):
                fn.cache_clear()
    allrows=[q for v in report.values() for q in v["witnesses"]]
    return dict(records=report,cores=counts,
                minimum_slack=str(min(Fraction(q["slack"]) for q in allrows)),
                largest_clear=str(max(Fraction(q["used"]) for q in allrows)),
                total=sum(v["expanded"] for v in report.values()))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check",action="store_true",help="Replay with saved rational weights")
    ap.add_argument("--row",nargs=3,type=int,metavar=("REAL","U","INDEX"))
    args=ap.parse_args()
    if args.row:
        import json
        print(json.dumps(lookup(*args.row),indent=2))
        raise SystemExit(0)
    file="m8_routes.json.gz"
    old=read_result(file) if args.check else None
    out=compute(old)
    if old is None:
        save_result(file,out,RESULTS)
    else:
        assert digest(old)==digest(out)
    print(out["total"],out["minimum_slack"],out["largest_clear"],digest(out))

