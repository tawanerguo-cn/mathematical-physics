"""Horner reduction in the exact three-, two- and one-ray alphabets."""
from v20rayform import pp,iszero
from collections import defaultdict
from time import monotonic

def lower(data,i,op):
    by=defaultdict(dict)
    while data:
        key,v=data.popitem()
        by[key[i]][key]=v
    lo=min(by)
    for a in range(max(by),lo,-1):
        target=by[a-1]
        block=by.pop(a)
        while block:
            key,v=block.popitem()
            if iszero(v):continue
            for terms in op:
                h=list(key);h[i]-=1
                for j in terms:h[j]+=1
                out=tuple(h)
                target[out]=v if out not in target else (target[out]+v)
    return {k:v for k,v in by[lo].items()if not iszero(v)}

def compact(data,D,show=False):
    t=monotonic()
    labels=tuple(map(lambda k:str(pp(k)),sorted(D)))
    s=['s','s + 1','r','r + 1','r + s + 1','x','x + 1','x + s + 1','x*r + x*s + x + r*s + r + s + 1']
    assert list(labels)==s[:len(labels)],labels
    # s+1=s+1, r+1=r+1, r+s+1=(s+1)+r, x+s+1=(s+1)+x,
    # Z=(1+s)(1+r)+x(1+r+s).
    steps={8:((1,3),(5,4)),7:((1,),(5,)),6:((5,),()),
           4:((1,),(2,)),3:((2,),()),1:((0,),())}
    for i,op in steps.items():
        if i>=len(labels):continue
        data=lower(data,i,op)
        if show:print('compact',i,len(data),round(monotonic()-t,2),flush=True)
    return data

