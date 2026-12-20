"""Rank of potential poles in the transferred chain."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from collections import Counter
from functools import lru_cache
from flint import fmpq_mat
from v20w13 import base_rows,legs,masks,emit,results

X=(1,0,0,0,0)
R=(0,1,0,0,0)
T=(0,0,1,0,0)
Y=(0,0,0,1,0)
L=(0,0,0,0,1)
C=(0,0,1,0,1)
D=(0,1,0,0,-1)
def pole(k):
    if isinstance(k,str):
        return dict(X=X,R=R,T=T,Y=Y,C=C,D=D,V=T,y=(1,1,0,0,0),Z=(1,1,0,1,0))[k]
    return tuple(sum(e[i]for i in legs(k))for e in zip(X,Y,C,D))
@lru_cache(None)
def rank(a):
    return fmpq_mat([pole(k)for k in a]).rank()

def ideal(x,m,U,fields):
    """Find x or Y in a sparse denominator ideal; shifts preserve divisibility."""
    if rank(fields)<4:return ()
    assert rank(fields)==4 and 'D' in fields
    for key,v,pos in (('X',2+x,0),('Y',m,1)):
        for mask in U:
            if pos not in legs(mask):continue
            rem=mask^(1<<pos)
            if rem not in (4,8,12):continue
            add=('C',)if rem==4 else ('D',)if rem==8 else ('C','D')
            if rem==12 and 12 in fields:add=(12,)
            if not set(add)<=set(fields):continue
            degree=U.count(mask)+sum(U.count(z)-1 for z in add if type(z)==int)
            if v<degree:continue
            # A correction from S12 requires D23 and exits this sector;
            # every new S13 or S14 denominator with 23 intact inserts x or Y.
            assert legs(mask)-{2,3}=={pos}
            return (key,mask,add,degree)
    raise AssertionError((x,m,U,fields))

def describe():
    T0=Counter();decomp=Counter()
    for j,I,J,G in base_rows():
        if set(I)!={13,15}:continue
        for c,h,(x,y,w,z),D0,n,d in G:
            if D0[4]>=0:continue
            for p in range(4):
                if D0[p]>=0:continue
                b=3-p%2
                U=tuple(sorted(masks(b,t)for t in J))
                B=tuple(sorted(set(U)))
                e,s=(w,z)if b==2 else (z,w)
                g=e-D0[b-2]-D0[b]-D0[4]
                m=3+y-len(I)
                assert x>=-2 and s>=-2 and g>=-1
                fields=(15,*B)
                if s< -1:fields+=('D',)
                if g<0:fields+=('C',)
                if m<0:fields+=('Y',)
                T0[p,B,fields,len(I),x,s,m,g]+=1
                decomp[p,U,fields,ideal(x,m,U,fields)]+=1
    return T0,decomp
if __name__=='__main__':
    A,D0=describe()
    counts=Counter()
    for (p,B,f,*_),z in A.items():counts[rank(f)]+=z
    print('ranks',counts)
    emit(results/'v20w13_rank.json',dict(counts=counts,rows=[[*k,v]for k,v in sorted(D0.items())]))
