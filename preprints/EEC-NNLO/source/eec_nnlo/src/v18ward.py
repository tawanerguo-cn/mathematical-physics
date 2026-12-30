"""Physical collinear tests of the exact all-dimensional symmetrized tree."""
from v16group import *
def labelled(h):
    t=defaultdict(zero)
    for c,k,e,P in blocks(False):
        if not P:continue
        for m,g in maps5:
            f=den(e,m)
            if sum(x&h==x for x in f)<h.bit_count():continue
            t[c,k,f]+=P.compose(*g)/12
    return {a:p for a,p in t.items()if p}
def degree(p,h):
    idx=[i for i,(j,k)in enumerate(edges) if (h>>j)&(h>>k)&1]
    return min(sum(m[i]for i in idx)for m,c in p.terms())
if __name__=='__main__':
    for h in (3,7,15):
        t=labelled(h)
        print(h,len(t),Counter((sum(a&h==a for a in e),degree(p,h))for (c,k,e),p in t.items()),flush=True)
