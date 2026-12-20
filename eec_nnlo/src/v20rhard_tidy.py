"""Merge equivalent exponents in the rational ring before expensive pole reduction."""
from v20rhard_fast import *
from v20jthirteen_fast import sums,combine_axis
from v20jfull_reduce import basis,descend
@lru_cache(None)
def bases(keys):return basis(keys)
def collapse(B,keys,d):
    if d==1:return canonical(B,keys)
    if d>3:return B
    for r in sums(keys):
        if len(B)<80:return B
        V=combine_axis(B,r)
        if len(V)<len(B):B=V
    if d==2:
        for j,ops in bases(keys):
            if len(B)<80:break
            if len(ops)>3:continue
            V=descend(B,j,ops,max(3*len(B)//2,90))
            if len(V)<len(B):B=V
    return B
def tidy(tab,L,N,nc,show=False):
    S,n=transfer(tab,L,N,nc,show,collapse)
    if len(S)>200 and len(L.order)<=5:S=collapse(S,Set(L.outconn).keys,len(L.order)-1)
    return S,n
if __name__=='__main__':
    keys=list(map(int,sys.argv[1:]))or [445,195,440]
    R,I=prepare(keys)
    for k in keys:
        z=compute(k,R[k],I[k],True,tidy)
        ref=json.loads(path(k).read_bytes())
        assert z['b']==ref['b']
        print('matched',k,z['seconds'],ref['seconds'],flush=True)
