"""Exact pinches and maximal cuts of the 3164 two-pole rows."""
from v20jetdbl import *
from v20jet4 import ang
from itertools import combinations

def addpow(X,pair,d=1):
    return tuple(v+d*int(i in pair)for i,v in enumerate(X))
def inc(D,i):
    return tuple(d+int(i==j)for j,d in enumerate(D))
def dec(D,i):
    return tuple(d-int(i==j)for j,d in enumerate(D))
def minus(I,m):
    v=list(I);v.remove(m)
    return tuple(v)

def split(T,priority=(0,1,3,4)):
    terms=defaultdict(Q);counts=Counter()
    for (k,J),P in T.items():
        for c,i,X,D,m,n in P:
            pair=tuple(j for j,d in enumerate(D)if d<0)
            if len(pair)!=2:continue
            assert pair in ((1,2),(2,3))
            counts[pair,c]+=1
            terms[(7,11)+(15,)*k,J,tuple(X),tuple(D),c,i]+=Q(m,n)
    keep=defaultdict(Q)
    while terms:
        new=defaultdict(Q)
        for (I,J,X,D,c,i),v in terms.items():
            if not v:continue
            if len(set(I))<3 or sum(t<0 for t in D)<2 or max(D)<=0:
                keep[I,J,X,D,c,i]+=v
                continue
            j=next(t for t in priority if D[t]>0)
            r=addpow(X,ang[j],-1);d=dec(D,j)
            if j==4:
                for mask,sign in [(7,-1),(11,-1),(15,1)]:
                    new[minus(I,mask),J,r,d,c,i]+=v*sign
                new[I,J,addpow(r,(0,1)),d,c,i]+=v
            else:
                mask=7 if j==0 else 11
                new[minus(I,mask),J,r,d,c,i]+=v
                new[I,J,addpow(r,(0,1)),d,c,i]-=v
                q=j^2
                assert D[q]==-1
                new[I,J,addpow(r,ang[q]),inc(d,q),c,i]-=v
        terms=new
    return {k:v for k,v in keep.items()if v},counts

def kind(I,D):
    if I==(7,11):return 'ind'
    if 7 not in I or 11 not in I:return 'one'
    if sum(i<0 for i in D)<2:return 'dbl'
    return 'top'

def group(keep):
    out=defaultdict(lambda:defaultdict(list))
    for (I,J,X,D,c,i),v in keep.items():
        tag=kind(I,D)
        K=(I.count(15),J) if tag=='dbl'else J if tag=='ind'else (I,tuple(j for j,d in enumerate(D)if d<0),J)
        out[tag][K].append([c,i,X,D,int(v.p),int(v.q)])
    return dict(out)

if __name__=='__main__':
    from v20raychoose import paths
    keep,counts=split(read());U=group(keep)
    print(counts)
    for tag,L in U.items():
        print(tag,{k:len(P)for k,P in L.items()})
        if tag=='ind':
            from v20jetind import angular
            T=angular(L);print('ind',len(T))
        if tag=='one':
            for I,p,J in L:
                print(I,p,J,paths(I,p,J)[:1])
        if tag=='dbl':
            W,C=mix(L,range(3))
            for pole in [0,1]:
                print(pole,sorted({(a,b)for (K,E,a,b,d)in W if d==pole}))
            for c in range(3):print(c,len(projected(L,c)[0]))
