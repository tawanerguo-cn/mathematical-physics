"""Labelled FAf R triple residue. Angular radial beta integrals at fixed y and s."""
from v20rvjet_rat import *
from v20natri_build import root,m
import json
from math import comb
# Powers of s,z=1-s,y,x=1-y,w=1-s*y.  L=xy, M=xy/z.
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,n):return tuple(n*x for x in a)
S,Z,Y,X,W=[tuple(int(i==j)for i in range(5))for j in range(5)]
L=add(X,Y);M=add(L,mul(Z,-1));Delta=add(M,S) # M-L
nil=(0,)*5
def shift(T,pw=nil,f=1):
    return {(add(p,pw),k):v*f for (p,k),v in T.items()if v and f}
def merge(*args):
    a={}
    for t in args:
        for k,w in t.items():put(a,k,w)
    return {k:v for k,v in a.items()if v}
def single(j,pw=nil,f=1):return {(pw,j):R(f)}
h=1+b
J0=single(0,mul(M,-1))
Jr=shift(J0,M,-1/b)
I1=single(1,add(add(Z,mul(Y,-1)),mul(W,-1)),1/b)
Iold=single(2,mul(Y,-1),1/b)
den=add(add(Z,mul(Y,-1)),mul(W,-1)) # 1/(M+y^2)
I2=merge(shift(I1,den,1-2*b),shift(J0,den))
def J1(c):return merge(shift(Jr),shift(J0,M,-1),shift(J0,mul(c,2)))
def J2(c,d,sg):
    T=merge(shift(J1(c),mul(d,2)),shift(Jr,M,-1),shift(J1(c),M,-1),shift(Jr,mul(c,2)))
    return merge(T,shift(Jr,add(c,d),sg*2/h),shift(J0,add(M,add(c,d)),-sg*2/h))
@lru_cache(None)
def angles(j,k):
    if j==k==-1:
        return shift(merge(shift(merge(Iold,shift(I1,f=-1)),mul(Delta,-2)),shift(I2,mul(Delta,-1),-1)),Y,2)
    if j==-1:
        if not k:return I2
        if k==1:return shift(merge(I1,shift(I2,Delta,-1),shift(J0,X,-1)),mul(Y,-1))
        if k==2:
            t=merge(shift(I1,Delta,-2),shift(I2,mul(Delta,2)),shift(Jr,X,-2),shift(J0,add(X,Delta),2),shift(J1(Y),mul(X,2)))
            return shift(t,mul(Y,-2))
    return {(0,0):J0,(1,0):J1(Y),(0,1):J1(X),(2,0):J2(Y,Y,1),(0,2):J2(X,X,1),(1,1):J2(Y,X,-1)}[j,k]
def gtree():
    path=root/'results/v20natri_g.json'
    if not path.exists():
        from v20natri_build import build
        build()
    return tuple(map(m.read,json.loads(path.read_text(encoding='utf8'))))
def symcheck():
    p,d=gtree();V=m.T.gens()
    def rot(r):return r.compose(*V[:3],V[4],V[3],V[6],V[5],*V[7:])
    assert rot(p)==p and rot(d)==d
    r,q=map(m.read,json.loads((root/'results/v9factor.json').read_text(encoding='utf8'))['FAf']['G'])
    mass0=(m.a,m.b,m.c);E=(m.x,m.y,1-m.x-m.y)
    def cycle(r,v):
        return r.compose(*V[:2],*[mass0[i]for i in v],*[E[2-v[2-i]]for i in range(2)],*V[7:])
    T=[(cycle(p,v),cycle(d,v))for v in ((0,1,2),(2,0,1),(1,2,0))]
    assert sum((x*q*prod((b for a,b in T if b!=y),start=m.I)for x,y in T),m.O)==3*r*prod((b for a,b in T),start=m.I)
    return True
@lru_cache(None)
def raw():
    p,d=gtree()
    out={}
    for ex,w in p.terms():
        i,j,k,x,y=map(int,ex[2:7]);o=int(ex[10])
        assert i+j+k==4
        if k==0 and j>0:j,k,x,y=k,j,y,x
        pw=(i+x+y-3,-i,i+k+y-2,i+j+x-2,0)
        c=R(w)*(-b)**o/(8*h)
        for (delta,g),v in angles(j-1,k-1).items():put(out,(add(pw,delta),g),v*c)
    return {k:v for k,v in out.items()if v}
def compact0(raw):
    out=raw
    for i,links in [(4,(0,2)),(3,(2,)),(1,(0,))]:
        dest={};bo={}
        for (pw,j)in out:bo[j]=min(bo.get(j,pw[i]),pw[i])
        for (pw,j),v in out.items():
            n=pw[i]-bo[j]
            z=list(pw);z[i]=bo[j]
            for k in range(n+1):
                put(dest,(tuple(w+k*int(q in links)for q,w in enumerate(z)),j),v*((-1)**k*comb(n,k)))
        out={k:v for k,v in dest.items()if v}
    return out
if __name__=='__main__':
    print(symcheck())
    d=compact0(raw())
    for j in range(3):
        L=[q for q,i in d if i==j]
        print(j,len(L),list(map(min,zip(*L))),list(map(max,zip(*L))))
        print([(q,str(d[q,j]))for q in L][:5])


