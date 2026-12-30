"""PG at fixed x_a,x_g and recoil. Rational angular reduction over QQ."""
from v20na_pp import add,coeffs,projected,x,y,A,B,m,W,r,s,zero,one,T,prod,comb
from flint import fmpq as Q
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
a=A+s
c=a+W+y
roots=(B,zero,-s,-W)
def value(p,i,v):
    g=list(T.gens());g[i]=v
    return p.compose(*g)
def cancel(p,d):
    if not p:return zero,one
    g=p.gcd(d)
    return p//g,d//g
def divide(p,i,v):
    h=value(p,i,v)
    t=T.gen(i)
    q=(p-h)//(t-v)
    assert q*(t-v)==p-h
    return q,h
def angular_blocks():
    p,L=projected(True)
    D=m*W*(B+m)**2*s*(B-y)*(y+s)**2*y**4
    assert prod(q**int(j)for q,j in L)==D*(a-x)*(c-x)**2
    q,R=divide(p,0,a)
    q,H=divide(q,0,c)
    q,J=divide(q,0,c)
    # p=R+(x-a)[H+(x-c)J+(x-c)^2 q]
    # p/((a-x)(c-x)^2)= -q - H/(c-x)^2 + J/(c-x)+ R/((a-x)(c-x)^2)
    return [cancel(-q,D),cancel(R,(W+y)**2*D),cancel(J*(W+y)**2-R,(W+y)**2*D),
        cancel(-H*(W+y)-R,(W+y)*D)]
def circ(n):
    # B^(2n) E[x^n | y]
    H=B*r*m*W+(A*B-2*m*W)*(B-y)
    Q=m*W*(A*B-m*W)*(r*B-B+y)*(B-y)
    return sum((H**(n-2*j)*Q**j*(comb(n,2*j)*comb(2*j,j))for j in range(n//2+1)),zero)
def xmean(p,d):
    v=coeffs(p,x)
    n=len(v)-1
    if n<0:return zero,one
    return cancel(sum((q*circ(i)*B**(2*(n-i))for i,q in enumerate(v)),zero),d*B**(2*n))
def split(p,d):
    extra=d
    Y=one
    ids=[]
    for i,v in enumerate(roots):
        n=0
        while not value(extra,1,v):
            n+=1
            extra=extra//(y-v)
            Y*=y-v
        if not n:continue
        ids.append((i,n))
    assert extra.degrees()[1]==0
    q=p//Y
    p=p-q*Y
    for i,n in ids:
        v=roots[i]
        d0=Y//(y-v)**n*extra
        t=value(d0,1,v)
        cur=p
        now=one
        for j in range(n,0,-1):
            u=value(cur,1,v)
            if u:yield (i,j),cancel(u,now*t)
            if j>1:
                cur=(t*cur-u*d0)//(y-v)
                now*=t
    if q:
        for i,g in enumerate(coeffs(q,y)):
            if g:yield (-1,i),cancel(g,extra)
@lru_cache(None)
def reduced():
    a=angular_blocks()
    a[0]=xmean(*a[0])
    return {(j,i,n):f for j,(p,d)in enumerate(a)for (i,n),f in split(p,d)}
if __name__=='__main__':
    for k,(p,d)in sorted(reduced().items()):
        print(k,len(p),d.factor(),flush=True)

