"""Splitting of two adjacent detector incidences for the higher cost m=1 orbits."""
from functools import lru_cache
from v20rhard_adjacent import Adjacent,options
import v20rthree_zero as Z

PAIRS={130:(13,15),160:(12,13),56:(13,15),57:(13,15),135:(28,29),
       129:(13,15),132:(12,13),156:(13,15),128:(13,15),109:(21,23),
       55:(13,15),162:(28,29),136:(28,29),131:(12,13)}


@lru_cache(None)
def adjacent_paths(key):
    d=Z.orbits()[key]
    e=tuple(m for m in d["members"][key][0] if m!=3)
    plans=next(p for cost,p in options(e) if tuple(p[0]["pair"])==PAIRS[key])
    return plans


def plan_paths(key,result):
    if key in (58,131,159) and not result.get("complete") and "shared" not in result:
        if result.get("partial"):
            raise ValueError("Incompatible separate-branch checkpoint; archive the old partial before combining 58, 131 and 159.")
        result["shared"]=[58,131,159]
    if "shared" in result and key==159:
        v=Z.orbits()[key]["paths"]
        assert tuple(v[-1]["knots"])==(13,23)
        return v[:-1]
    if "adjacent" in result:
        return adjacent_paths(key)[:1] if key==131 and "shared" in result else adjacent_paths(key)
    if key in PAIRS and not result["branches"] and "partial" not in result:
        result["adjacent"]=list(PAIRS[key])
        return adjacent_paths(key)[:1] if key==131 and "shared" in result else adjacent_paths(key)
    return Z.orbits()[key]["paths"]


def planned(e,branch):
    knot=tuple(branch.get("knots",()))
    if "pair" in branch:
        return Adjacent(e,tuple(branch["pair"]),branch["endpoint"],4)
    if knot:
        return Z.R.K.Folded(e,knot,shifted=bool(branch.get("shifted")))
    return Z.E.Ordinary(e)


def audit(D,S,order):
    keys=set(k for A in S.values()for k in A)
    if not keys:
        return []
    rays=Z.E.audit(D,keys,tuple(sorted(order)),False)
    assert all(m>0 for v,n,m in rays if n==0)
    return [len(rays),sum(n==0 for v,n,m in rays)]
