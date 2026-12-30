"""Cross-slope movement for cuts with five or six real particles (section 106)."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import multiplicity5 as f
import multiplicity6r as rings
import multiplicity6t as theta
from common import RESULTS, read_result, save_result, digest
from multiplicity6r_tangent import slopes, candidates


def five_face(shape,bridges,x,y,m,n):
    """Opposite marks with the same positive spectator j. c_j(x+y)=2."""
    kind,ns,root,loc=shape
    assert kind in ('K','P')
    l,_,tree,forest=f.polynomials(kind,ns,root)
    parts=f.groups(loc)
    d=(*[a+b for a,b in zip(x,y)],0)
    assert len(d) == 16 and len(bridges)+l==15
    def value(t):
        return sum(d[k] for k in f.bits(t))
    assert max(sum(x[k] for k in f.bits(t)) for t in tree) == m-4
    assert max(sum(y[k] for k in f.bits(t)) for t in tree) == n-4
    U=m+n-8
    if max(value(t) for t in tree)!=U:return 'tree'
    eqs=[]
    def sub(a,b):return [x-y for x,y in zip(a,b)]
    def add(a,b):return [x+y for x,y in zip(a,b)]
    def tie(rows):
        eqs.extend(sub(r,rows[0]) for r in rows[1:])
        return rows[0]
    def vec(mask):return [(mask>>k)&1 for k in range(17)]
    one=vec(1<<16)
    u=tie([vec(t) for t in tree if value(t)==U])
    terms=[(sum(parts[k] for k in f.bits(t)),value(F)-U,sub(vec(F),u))
           for F,t in forest]
    terms+=[(mask,d[k],vec(1<<k)) for k,mask in enumerate((*bridges,31),l)]
    h={}
    def slot(a,b):
        key=(1<<a)|(1<<b)
        return [(v,r) for mask,v,r in terms if mask&key==key]
    for a,b in combinations(range(5),2):
        h[a,b]=max(v for v,r in slot(a,b))
    def active(a,b):
        return [r for v,r in slot(a,b) if v==h[a,b]]
    for a,b in ((2,3),(2,4),(3,4)):
        assert h[a,b]==0
        eqs.extend(active(a,b))
    for i in (0,1):
        ans=[]
        for k in (2,3,4):
            lim=3 if k==2 else 1
            assert h[i,k]<=lim
            if h[i,k]==lim:
                ans.extend(sub(r,one) if k==2 else r for r in active(i,k))
        if not ans:return 'T'
        tie(ans)
    assert h[0,1]<=4
    W=active(0,1) if h[0,1]==4 else []
    if h[0,2]==h[1,2]==3:
        W.extend(sub(add(a,b),one) for a in active(0,2) for b in active(1,2))
    if not W:return 'W'
    tie(W)
    assert all(sum(a*b for a,b in zip(row,x+(0,1)))==0 for row in eqs)
    assert all(sum(a*b for a,b in zip(row,y+(0,1)))==0 for row in eqs)
    return 17-f.rank(eqs)


def five(base=RESULTS):
    data=read_result(f.SOURCE,base)
    refs=data["blocks"]
    @lru_cache(None)
    def block(idx,perm):
        kind,ns,root,loc,d,U=refs[idx]
        ns=tuple(ns)
        raw=tuple(loc[perm.index(i)] for i in range(5))
        lifts=defaultdict(set)
        for up,mapping in f.action(kind,ns,root):
            key=tuple(up[k] for k in raw)
            lifts[key].add(tuple(d[j] for j in mapping))
        key=min(lifts)
        if perm==f.IDENTITY:assert key==tuple(loc)
        return (kind,ns,root,key),tuple(sorted(lifts[key]))
    @lru_cache(None)
    def arms(loc,name,i,j,perm):
        left=f.below(f.groups(loc),name=='same')[i]
        right=f.trees(f.ALL,name=='opposite')[j]
        return f.branch(left,perm),f.branch(right,perm)
    def topology(row,ins,perm):
        idx,name,i,j,_,_=row
        shape,lifts=block(idx,perm)
        a=arms(tuple(refs[idx][3]),name,i,j,perm)
        ext=() if not ins else (ins[0],ins[1],f.relabel(perm)[ins[2]])
        return (shape,a,ext),lifts
    cases=list(f.cases(data))
    groups=defaultdict(list)
    for row,ins,_,m in cases:
        k,lifts=topology(row,ins,f.IDENTITY)
        for d in lifts:groups[k].append((m,d))
    hist=Counter()
    all_marks=defaultdict(set)
    for perm in f.ROLES[:3]:
        for row,ins,_,m in cases:
            k,lifts=topology(row,ins,perm)
            all_marks[k].add(m)
    types=Counter()
    for values in all_marks.values():
        types[tuple(sorted(values))]+=2
    for perm in f.ROLES[3:]:
        ren=f.relabel(perm)
        for row,ins,_,n in cases:
            k,lifts=topology(row,ins,perm)
            shape,a,ext=k
            for m,x in groups.get(k,()):
                if m>=n:continue
                if perm[2]!=2:
                    hist[m,n,'distinct_j']+=6*len(lifts)
                    continue
                assert not ext and shape[0] in ('K','P') and all(not ring for _,ring in a)
                bridges=a[0][0]+a[1][0]
                xx=x+tuple(f.LIMIT[t] for t in bridges)
                for y in lifts:
                    yy=y+tuple(f.LIMIT[ren[t]] for t in bridges)
                    result=five_face(shape,bridges,xx,yy,m,n)
                    hist[m,n,str(result)]+=6
                    assert isinstance(result,str) or result>=3
    assert sum(hist.values()) == 81450
    return dict(source=f.SOURCE,source_digest=digest(data),
                columns=["m","n","reason_or_dimension","pairs"],
                counts=table(hist),single_mark_support=table(types))


def table(hist):
    return [[*key,int(n)] for key,n in sorted(hist.items())]


def occupancy(axes, size, by_order, coincident, full):
    """Record a fixed graph and fixed single mark, permitting only m=8,...,11."""
    by_mark=defaultdict(lambda: defaultdict(list))
    for m, tag, x in axes:
        if 8<=m<=11:
            by_mark[tag][m].append(x)
    for slots in by_mark.values():
        marks=tuple(sorted(slots))
        by_order[marks]+=size
        if len(marks)<3:
            continue
        for k in range(3,len(marks)+1):
            for part in combinations(marks,k):
                if any(full(rs) for rs in product(*(slots[m] for m in part))):
                    coincident[part]+=size

def ring_span(shape, u, i, j, m, n, w):
    c, d = u[:4], (*u[4:], 0)
    top, h, masks = rings.vertices(shape, d, True)
    rows, used, dm = rings.active(c, h)
    eqs, cols = list(rows), []
    for k, (start, group) in enumerate(rings.support(*shape)[1]):
        maxima = [r+4 for r in range(start, start+len(group)+1) if d[r] == top[k]]
        cols.append(maxima[0])
        eqs.extend({r: 1, cols[-1]: -1} for r in maxima[1:])
    for mask, indices, k in masks:
        val = sum(d[t] for t in indices) - (top[k] if k >= 0 else 0)
        for r in rings.MASK[mask]:
            if r in used and val == h[r]:
                eqs.append(rings.vec((20+r,) if k < 0 else (20+r, cols[k]),
                                      [4+t for t in indices]))
    a, b, q, v = rings.forest(c, h)
    assert min(c) == 0 and a+b == w and v == q+2*w and b > 0 and a > 0
    assert sum(top)+sum(c)+q+2*w == (m-1)*a+(n-1)*b
    def mark(p, s):
        k = next(k for k in range(4) if h[rings.ID[p, k+2]]-c[k] == s)
        return {20+rings.ID[p, k+2]: 1, k: -1}
    aa, bb = mark(0, a), mark(1, b)
    ops = rings.combi
    tests = [ops((1, dm), (1, rings.vec(cols)), (1-m, aa), (1-n, bb)),
             ops((1, aa), (1, bb), (-1, {19: 1})), {18: 1}]
    for k in range(4, 18):
        tests.append(ops((1, {k: 1}), (-i[k], aa), (-j[k], bb)))
    val = (*u, 0, w, *h)
    basis, initial = {}, None
    for t, row in enumerate(eqs + tests):
        if t == len(eqs):
            initial = len(basis)
        assert sum(val[k]*a for k, a in row.items()) == 0
        tmp = row
        while tmp:
            k = max(tmp)
            if k not in basis:
                basis[k] = tmp
                if t >= len(eqs):
                    return 20 + len(used) - initial, t-len(eqs)
                break
            tmp = ops((basis[k][k], tmp), (-tmp[k], basis[k]))
    return 20 + len(used) - initial, -1


def check_rings(base=RESULTS):
    data = read_result(rings.SOURCE, base)
    assert digest(data) == rings.EXPECTED
    out, sizes = rings.collect(data)
    del data
    by = defaultdict(list)
    for (m,*shape), axes in out.items():
        for x,(p,idx) in axes.items():
            by[tuple(shape)].append((m, p, x, idx))
    count, details, occ, hits = Counter(), Counter(), Counter(), Counter()
    for shape, items in by.items():
        def together(rs):
            key=(0,*shape)
            ws=[rings.weights(key,v,True) for v in rs]
            return rings.feasible(key,rs,ws,range(len(rs)),True)==3
        occupancy(((m,p,x) for m,p,x,i in items),sizes[items[0][0],*shape],occ,hits,together)
        for e1,e2 in combinations(items,2):
            if e1[0] == e2[0] or e1[1] == e2[1]:
                continue
            (m,p,x,r1),(n,q,y,r2) = (e1,e2) if e1[1] == 8 else (e2,e1)
            assert p == 8 and q == 0
            size = sizes[m,*shape]
            assert size == sizes[n,*shape]
            dd = tuple(a-b for a,b in zip(y[4:], x[4:]))
            h,du,dh = slopes(shape,x,dd)
            vv = candidates(tuple(x[:4]),h,du-(n-m),dh,-1)
            count[m,n,len(vv)] += size
            for vec in vv:
                den = vec[-1]
                dr = (*vec[:4], *(t*den for t in dd))
                w = 40*max(map(abs,dr)) + 1
                u = tuple(w*a+b for a,b in zip(x, dr))
                dim,k = ring_span(shape,u,x,y,m,n,w)
                assert k==0 and dim>=3
                details[m,n,dim] += size
    assert sum(num*size for (m,n,num),size in count.items())==sum(details.values())
    for func in (rings.active,rings.forest,rings.support):
        func.cache_clear()
    return dict(source=rings.SOURCE,source_digest=rings.EXPECTED,
                columns=["m_first_mark","n_second_mark","vertices","pairs"],
                counts=table(count),rank_dimensions=table(details),
                signed_negative_empty=True,first_test_always_increases_rank=True,
                single_mark_support=table(occ),three_or_more_common=table(hits))


def dim(key,z):
    import numpy as np
    highest,src,active,unused_c,ties,unused_d,coeff=theta.common(key,z)
    unit=np.eye(20,dtype=np.int64)
    uref=sum(unit[j] for j in highest[0])
    rows=[sum(unit[j] for j in t)-uref for t in highest[1:]]
    rows+=[unit[15+j] for j in range(4) if z[4+j]==0]
    transform=np.zeros((20,20),dtype=np.int64)
    transform[:4]=unit[15:19]
    transform[19,19]=1
    for i in active:
        v=[sum(unit[j] for j in term)-(uref if len(term)>1 else 0) for term in src[i]]
        rows.extend(t-v[0] for t in v[1:])
        transform[4+i]=v[0]
    rhs=np.vstack((rows,np.asarray(ties)@transform))
    return 20-f.rank(rhs.tolist())


def double_vertical(key,x,y,m):
    """Test zero-angle candidates in the span of a single and a double label."""
    if m>9:
        return 0
    d=tuple(b-a for a,b in zip(x[8:],y[8:]))
    if min(d)<0:
        return 0
    U=max(sum(d[p] for p in term) for term in theta.inner(key[0])[1])
    if U>9-m:
        return 0
    count=0
    for k in range(-1,4):
        c=tuple(int(a==k) for a in range(4))
        Q=9-m-U-sum(c)
        if Q<0:
            continue
        v=(1-x[0],1-x[1],Q,U,*c,*d)
        if theta.face(key,v,0)!=3:
            continue
        assert dim(key,v)>1
        count+=1
    return count


def check_theta(base):
    data=read_result("theta6.json.gz",base)
    sha=digest(data)
    out,sizes=theta.groups(data)
    del data
    by=defaultdict(list)
    for (key,m),axes in out.items():
        for index,ok,x in axes:
            by[key].append((m,index,ok,x))
    del out
    hist,vert,occ,hits,counts=Counter(), Counter(), Counter(), Counter(), Counter()
    witnesses={}
    for key,ax in by.items():
        size=sizes[key]
        def together(rs):
            y=tuple(map(sum,zip(*rs)))
            return theta.face(key,y,len(rs))==3
        occupancy(((m,x[:2],x) for m,k,ok,x in ax if ok and sum(x[:2])==1),
                  size,occ,hits,together)
        for a,b in combinations(ax,2):
            m,i,ok,x=a
            n,j,ok2,y=b
            if m==n or x[:2]==y[:2]:
                continue
            cat="sd" if sum(x[:2])!=sum(y[:2]) else "opposite"
            if (cat=="sd" and sum(x[:2])==2) or (cat=="opposite" and m>n):
                m,n=n,m
                x,y=y,x
                i,j=j,i
            selected=int(ok and ok2)
            t=(cat,m,n,selected)
            z=theta.add(x,y)
            layer=theta.face(key,z)
            assert layer in (0,1,3)
            d=dim(key,z) if layer==3 else 0
            if layer==3:
                assert d>=2
            hist[(*t,layer,d)]+=size
            counts[t]+=size
            if d==2:
                assert (cat,m,n)==("sd",9,11)
                witnesses.setdefault(str(selected),dict(key=key,indices=[i,j],axes=[x,y]))
            if cat=="sd":
                assert n==11
                vert[m,selected,double_vertical(key,x,y,m)]+=size
    assert sum(v for (*_,layer,d),v in hist.items() if d==2)==272160
    assert sum(v for (*_,ok,layer,d),v in hist.items() if d==2 and ok)==90720
    for func in (theta.inner,theta.weights,theta.forest_values,theta.frows):
        func.cache_clear()
    return dict(source="theta6.json.gz",source_digest=sha,
                columns=["kind","m","n","both_matched","layer","dimension","pairs"],
                counts=table(hist),totals=table(counts),witnesses=witnesses,
                vertical_nonextreme_candidates=table(vert),vertical_extreme_candidates=0,
                single_mark_support=table(occ),three_or_more_common=table(hits))


def compute(base=RESULTS):
    return dict(five=five(base),rings=check_rings(base),theta=check_theta(base))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=RESULTS,help="both input and output directory")
    args=parser.parse_args()
    report=compute(args.out)
    save_result("mixed_slope.json",report,args.out)
    for name,record in report.items():
        print(name,sum(row[-1] for row in record["counts"]),record["single_mark_support"],
              record.get("three_or_more_common"))
