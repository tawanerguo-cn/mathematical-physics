"""Hard boundary orders of the two near cuts at slope ten, §127."""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path
from functools import lru_cache
from adjacent import A, B, H, K, J, Q, HARD, skeletons
from common import RESULTS, save_result


@lru_cache(None)
def side_bound(single, tree, at, ax):
    # K is the smaller branch and J the larger. Q is the single total.
    x, j, d, s, v = ax
    bits = [A,B,H] + ([Q] if single else [K,J])
    energy = {A:0, B:0, H:x, K:s, J:j, Q:j}
    first = {m:(energy[m],m in (A,B)) for m in bits}
    first["N"] = (v,True)
    den = 0
    num = 0
    arcs = []

    def merge(i,m,n):
        nonlocal num
        w = min(first[m][0], first[n][0])
        anti = all(first[k][1] or first[k][0]>w for k in (m,n))
        first[i] = w,anti
        num += w

    def virtuality(m, shifted):
        # A and/or B in a wide-angle cluster.
        if m & (A|B):
            z = [energy[i] for i in bits if i & m and i not in (A,B)]
            if m&A and m&B:
                z.append(d)
            return min(z)
        if m&H and m&Q:
            b = s if m&Q == K else j
            return min(x+b, min(x,b)+v) if shifted else x+b
        if shifted:
            return min(energy[i] for i in bits if i&m)+v
        assert m == Q and not single
        return j+v+d

    groups = (*bits, *tree)
    for m in sorted((*tree,HARD), key=int.bit_count):
        children = [k for k in groups if k!=m and k&m==k and
                    not any(k!=p and p!=m and k&p==k and p&m==p for p in tree)]
        assert len(children)==2
        new = []
        for k in children:
            if k==at:
                merge("insert",k,"N")
                arcs.append((k,"insert"))
                den += virtuality(k,True)
                new.append("insert")
            else:
                new.append(k)
        arcs.extend((k,m) for k in new)
        if m!=HARD:
            merge(m,*new)
            den += virtuality(m, bool(at and at != m and at & m == at))
    jet = {k for k,(w,ok) in first.items() if ok and k not in ("N",)}
    # A and B are counted globally. A boostable insert joins the soft tree.
    iv = len(jet)-2
    ie = sum(i in jet and k in jet for i,k in arcs)+int("insert" in jet)
    root = sum(i in jet and k==HARD for i,k in arcs)
    return num-den, iv, ie, root


def rows():
    for x,j,d,s in product(range(2),repeat=4):
        if s < j or x+j+d==0:
            continue
        for v in sorted({max(x,j),max(x,s)}):
            ax = x,j,d,s,v
            for closed in (False,True):
                if closed and s!=j:
                    continue
                hist = Counter()
                limits = Counter()
                for single_n in (True,False):
                    one = skeletons(True,single_n)
                    two = skeletons(False,not single_n)
                    for left,right in product(one,two):
                        if right[2]!=closed:
                            continue
                        near = side_bound(True,*left[:2],ax)
                        pair = side_bound(False,*right[:2],ax)
                        net,nv,ne,root = (a+b for a,b in zip(near,pair))
                        # The y Jacobian costs s-j and nonuniform branch
                        # emission changes its denominator and vertex equally.
                        base = j+3*x+d+(s-j)+2*v+2*j+net
                        boost = (3+ne)-(4+nv)+(root+1)//2 if d else 0
                        score = base+max(0,boost)
                        assert score>=0, (ax,left,right,score)
                        if score==0:
                            assert boost>=0 and (x,j,d,v)==(0,0,1,0)
                            if closed:
                                assert root in (1,2) and s==0
                            else:
                                assert root==0 and not single_n
                            limits[int(single_n),root,4+nv,boost] += 1
                        hist[score]+=1
                assert sum(hist.values()) == (270 if closed else 2430)
                yield {"axis":list(ax), "closed":closed, "minimum":min(hist),
                       "hist":[[k,t] for k,t in sorted(hist.items())],
                       "critical":[[*k,t] for k,t in sorted(limits.items())]}


def compute():
    table = list(rows())
    totals = {k:sum(t[-1] for a in table if a["closed"]==v for t in a["critical"])
              for k,v in (("open",False),("closed",True))}
    assert totals=={"open":224,"closed":270}
    return {"axes":["x","j","d","s","v"], "table":table, "critical_totals":totals,
            "critical_fields":["single_N","forced_F","vertices","gain","count"]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS)
    args = p.parse_args()
    out = compute()
    save_result("adjacent_hard.json",out,args.out)
    print(out["critical_totals"])

