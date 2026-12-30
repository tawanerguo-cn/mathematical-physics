"""Whole rays, simultaneous hard poles, and the disconnected zero-slope subset."""
from v20rpair import *
from v20input import colors
def check():
    R=list(rays());ids={(i,c)for i,c,l in R}
    stats=Counter(l for i,c,l in R)
    assert len(ids)==len(R)==354
    assert stats=={1:42,2:293,3:19}
    assert Counter(c for i,c,l in R)=={2:286,3:61,4:7}
    assert all(((i,c) in ids)==((3|1<<c)in e or
          (1|1<<c)in e and (2|1<<c)in e)
        for i,(e,m,V) in enumerate(directions('RR'))for c in (2,3,4))
    tied=Counter(Counter(i for i,c,l in R).values())
    assert tied=={1:276,2:39}
    hard=Counter();inner=Counter();extra=Counter()
    for i,c,l in R:
        for E,sign,perm,T in physical(i,c):
            key=tuple(sorted({m for m in E if m<8}))
            inner[key]+=1
            if 7 not in E:assert {5,6}<=set(key)
            else:assert 6 not in key
            h0={m&7 for m in E if m&24==24 and m!=24}
            for q,r in combinations(sorted(h0),2):
                hard[q,r]+=1
                if q&r!=q:extra[q,r]+=1
    assert set(extra)=={(1,2),(5,6)}
    # In the chart with y_1=1 both non-nested differences give A-1.
    zeros=[]
    for S in range(1,31):
        slope=sum(v for i,v in enumerate((3,3,2,-1,1))if S>>i&1)-int(S&11==11)
        if not slope:zeros.append(S)
    assert zeros==[24]
    supports={1,2,4,8,16,11,9}
    for m in range(1,16):
        supports.add((m&3)|12*bool(m&4)|16*bool(m&8))
    assert 24 not in supports
    return {'rays':len(R),'tied_families':tied[2],
        'lower_bound_counts':dict(stats),
        'hard_pairs':{str(m):k for m,k in sorted(hard.items())},
        'non_nested':{str(m):k for m,k in sorted(extra.items())},
        'angular_masks_after_split':{str(m):k for m,k in sorted(inner.items())},
        'zero_slope_subsets':zeros,'support_count':len(supports)}
if __name__=='__main__':print(check())
