"""One free rapidity gap: rational decomposition after the transverse convolution."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_three import results,Q,P,b,one
from collections import defaultdict,Counter
from functools import cache
from math import factorial,comb
import json
def table(u,k,mirror=False):
    stamp='m'if mirror else 't'
    return [(i,tuple(h),P(list(map(Q,t))))for i,h,t in json.loads((results/f'v20backrad_{stamp}_{u}_{k}.json').read_text())]
@cache
def polyXY(l,i,j):
    C=Counter({(0,0):1})
    for n,s,t in [(l,-1,-1),(i,1,-1),(j,-1,1)]:
        for _ in range(n):
            R=Counter()
            for (x,y),v in C.items():
                R[x,y]+=v;R[x+1,y]+=s*v;R[x,y+1]+=t*v
            C=R
    return {(x,y):Q(v,2**(i+j))for (x,y),v in C.items()if v}
def form(u,k,mirror=False):
    A=defaultdict(lambda:P([]))
    for i,h,q in table(u,k,mirror):
        x,y,z,l,t,j,r,p,a,c=h
        if u==2:x,y,z,l,t,j=y,z,x,j,l,t
        assert t+j<=1
        m=x+y+l+a+c
        for (xx,yy),w in polyXY(l,t,j).items():
            for dm,dz,sgn in ([(0,0,1),(0,1,-1),(1,0,-1)]if t+j else [(0,0,1)]):
                if z+dz>=0 and u!=3:continue
                A[i,z+dz,m+dm,x+xx,y+yy,r,p,a,c]+=q*(w*sgn)
    return {d:v for d,v in A.items()if v}
@cache
def reduce(x,y,r,p,a,c):
    # X=k1^2, Y=k2^2, A=Y+rX, C=(1+r)A-r.
    if a>0:
        return merge([(1,reduce(x,y+1,r,p,a-1,c)),(1,reduce(x+1,y,r+1,p,a-1,c))])
    if c>0:
        return merge([(1,reduce(x,y,r,p+1,a+1,c-1)),(-1,reduce(x,y,r+1,p,a,c-1))])
    if a<0 and c<0:
        return merge([(1,reduce(x,y,r-1,p+1,a+1,c)),(-1,reduce(x,y,r-1,p,a,c+1))])
    if a==c==0:
        return {('G',x,y,r,p):1}if max(x,y)<0 else {}
    if max(x,y)<0:
        if a<0:
            return merge([(1,reduce(x+1,y,r+1,p,a-1,c)),(1,reduce(x,y+1,r,p,a-1,c))])
        return merge([(1,reduce(x+1,y,r,p+1,a,c)),(1,reduce(x,y+1,r-1,p+1,a,c)),
                     (-1,reduce(x,y,r-1,p,a,c+1))])
    if x>=0 and y<0:
        return reduce(y,x,-r-p-a-2*c,p,a,c)
    if y>0:
        if a<0:
            return merge([(1,reduce(x,y-1,r,p,a+1,c)),(-1,reduce(x+1,y-1,r+1,p,a,c))])
        return merge([(1,reduce(x,y-1,r,p-1,a,c+1)),(1,reduce(x,y-1,r+1,p-1,a,c)),
                      (-1,reduce(x+1,y-1,r+1,p,a,c))])
    assert y==0
    if c<0:
        return {('C',x,c,r,p):1}if x<0 else {}
    return {('A',x,a,r,p):1}
def merge(L):
    C=Counter()
    for w,X in L:
        for d,t in X.items():C[d]+=t*w
    return {d:t for d,t in C.items()if t}
def compact(u,k,mirror=False):
    A=defaultdict(lambda:P([]))
    for (i,z,m,x,y,r,p,a,c),q in form(u,k,mirror).items():
        if u in (0,3):assert not a and not c
        for tag,t in reduce(x,y,r,p,a,c).items():
            A[(i,z,m,*tag)]+=q*t
    return {k:t for k,t in A.items()if t}
def info():
    for u in range(4):
        for k in (2,3):
            T=compact(u,k)
            print(u,k,len(T),Counter(d[3]for d in T),Counter((d[1],d[2])for d in T))
            print('A',Counter((d[4],d[5])for d in T if d[3]=='A'))
if __name__=='__main__':info()

