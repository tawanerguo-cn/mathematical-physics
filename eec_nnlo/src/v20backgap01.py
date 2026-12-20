"""RR two free gaps 01+23. Transverse tensor and massive/massless scalar reduction."""
from v20rvjet_rat import Q,P,R,b,put,combine,gamma,reg,ctx
from v20rvjet_aweight import cv
from v20input import results,colors
from v20rfseven_guard import install
from collections import Counter,defaultdict
from functools import cache
from math import comb
from time import monotonic
import json,sys
ctx.threads=1
h=1+b
# Remaining powers in l,r,(1+l),(1+lr),(1+r),T.
zero=(0,)*6
def add(*args):return tuple(map(sum,zip(*args)))
def shift(a,i,n):return a[:i]+(a[i]+n,)+a[i+1:]
def swap(q,e=0,c=0):
    l,r,a,d,p,t=q
    return l,l-r-p-e-2*c,d,a,p,t
def rows(k):
    fn=results/f'v20backrrone_01_{k}.json'
    return json.loads(fn.read_text(encoding='utf8'))
@cache
def outer(z,m):
    # G(-z,-h-m), the line with index -z is the third spectator.
    if z>=0:return R(),()
    return gamma(((1+z,1),(2+m,2),(-z-m-2,-2)),
                 ((-z,0),(-1-m,-1),(3+z+m,3)))
@cache
def bubble(m,n):
    if m<=0 or n<=0:return R(),()
    return gamma(((1-m,1),(1-n,1),(m+n-1,-1)),
                 ((m,0),(n,0),(2-m-n,2)))
@cache
def poly2(l,i,j):
    # (1-X-Y)^l [(1+X-Y)/2]^i [(1-X+Y)/2]^j
    w=Counter({(0,0):1})
    for n,a,c in [(l,-1,-1),(i,1,-1),(j,-1,1)]:
        for _ in range(n):
            v=Counter()
            for (x,y),q in w.items():
                v[x,y]+=q
                v[x+1,y]+=q*a
                v[x,y+1]+=q*c
            w=v
    return {m:Q(q,2**(i+j))for m,q in w.items()if q}
@cache
def tensor(l,i,j):
    # Project t1,t2 on P=t1+t2 and average orthogonal directions.
    out={}
    for u in range(i+1):
        for v in range(j+1):
            if (u+v)%2:continue
            k=(u+v)//2
            d=R((-1)**v*comb(i,u)*comb(j,v))
            for f in range(k):d*=R(1+2*f)/(2*h-1+2*f)
            for a in range(k+1):
                A=poly2(l,i-u+2*a,j-v)
                for w in range(k+1):
                    B=poly2(i+j-2*w,0,0)
                    c0=d*((-1)**(a+k-w)*comb(k,a)*comb(k,w)*4**w)
                    for (x,y),q in A.items():
                        for (z,m),r in B.items():
                            put(out,(x+k-a,y,z+w,m+w),c0*(q*r))
    return {i:v for i,v in out.items()if v}
@cache
def form(d):
    x,y,z,l,i,j,*q,e,c=d
    m=x+y+l+e+c
    out={}
    for (dx,dy,dz,dm),val in tensor(l,i,j).items():
        w,H=outer(z+dz,m+dm)
        if not w:continue
        put(out,(x+dx,y+dy,e,c,tuple(q),H),w*val)
    return out

@cache
def red(x,y,e,c):
    # Each output key is (type, x, exponent, exponents-of-energy, exchanged).
    out=Counter()
    def rec(a,b,p,q,d=zero,w=1,mirror=False):
        for (tag,m,n,ee,s),k in red(a,b,p,q).items():
            out[tag,m,n,add(swap(d)if s else d,ee),int(s)^mirror]+=w*k
    if e>0:
        # E=T(Y+rX)-lr
        rec(x,y+1,e-1,c,(0,0,0,0,0,1))
        rec(x+1,y,e-1,c,(0,1,0,0,0,1))
        rec(x,y,e-1,c,(1,1,0,0,0,0),-1)
    elif c>0:
        rec(x,y+1,e,c-1,(0,0,0,0,1,0))
        rec(x+1,y,e,c-1,(0,1,0,0,1,0))
        rec(x,y,e,c-1,(0,1,0,0,0,0),-1)
    elif e<0 and c<0:
        rec(x,y,e+1,c,(0,-1,0,0,1,0))
        rec(x,y,e,c+1,(0,-1,0,0,0,1),-1)
    elif e==c==0:
        if max(x,y)<0:out['G',x,y,zero,0]=1
    elif max(x,y)<0:
        t=int(e<0)
        w=(-t,-1,0,0,1-t,t)
        rec(x,y+1,e,c,w)
        rec(x+1,y,e,c,shift(w,1,1))
        rec(x,y,e+t,c+1-t,(-t,-1,0,0,0,0),-1)
    elif y<0:
        for (tag,m,n,ee,s),k in red(y,x,e,c).items():
            assert not s
            out[tag,m,n,shift(ee,1,-e-2*c),1]+=k
    elif y>0:
        t=int(e<0)
        w=(0,0,0,0,t-1,-t)
        rec(x,y-1,e+t,c+1-t,w)
        rec(x,y-1,e,c,add(w,(t,1,0,0,0,0)))
        rec(x+1,y-1,e,c,(0,1,0,0,0,0),-1)
    elif c<0:
        if x<0:out['C',x,c,zero,0]=1
    else:
        assert e<0
        out['E',x,e,zero,0]=1
    return {k:v for k,v in out.items()if v}
# E master F, tadpole H, both using W=[x z^2 (1-y)/(1-z)]^b, x=l/T,y=lr/T,z=1/T.
# Common gamma factor Gamma(1-b).
@cache
def massive(m,n):
    out={}
    if not n:return {}
    def rec(i,j,d,c):
        for (w,z),q in massive(i,j).items():put(out,(add(w,d),z),q*c)
    if m<=0:
        p=-m
        for i in range(p+1):
            # Shift by P/(1+r), then integrate the radial polynomial.
            a,g=gamma(((n-1-i,-1),),((n,0),))
            for j in range(i):a*=h+p-i+j
            put(out,((0,1+i-n,0,0,n-2-2*p,-1-i),1),a*comb(p,i))
    elif m==n==1:
        put(out,((0,0,-1,0,0,0),0),1/b)
    elif n>1:
        rec(m-1,n,(0,0,-1,0,1,1),1)
        rec(m,n-1,(0,0,-1,0,0,0),-(2*h-2*m-n+1)/(n-1))
    else:
        rec(m-1,1,(0,0,-1,0,1,1),(m+1-2*h)/(m-1))
        rec(m-1,2,(0,1,-1,0,0,1),R(-2,m-1))
    return {k:v for k,v in out.items()if v}
@cache
def evaluate(tag,x,y):
    if tag in ('G','C'):
        q,g=bubble(-x,-y)
        v=shift(zero,4,-2-2*x)if tag=='C'else zero
        return g,{(v,0):q}
    return gamma(((1,-1),))[1],massive(-x,-y)

def mapx(p):
    l,r,a,d,c,t=p
    # l=x/z,r=y/x,L=(1-y)/z,B=(1-x)/z,D=(x+y)/x,T=1/z;
    # x=t*u,y=t*(1-u),z=1-t, dlog l dlog r=dt du/[tz u(1-u)].
    return l-1,-l-a-d-t-1,l-r-c-1,r-1,d,a

def compact(k):
    A={};stat=Counter()
    for col,rt,d,q0 in rows(k):
        assert sum(d[:6])+sum(d[-2:])==-k,(d,k)
        q=R(P([Q(v)for v in q0]))
        for (x,y,e,c,p,H),w in form(tuple(d)).items():
            for (tag,m,n,u,f),fac in red(x,y,e,c).items():
                l,r=rt
                par=(l,l-r if f else r)
                pw=add(swap(p)if f else p,u)
                put(A,(col,par,tag,m,n,pw,H),q*w*fac)
    out=defaultdict(dict)
    for (col,par,tag,m,n,pw,H),q in A.items():
        if not q:continue
        g,V=evaluate(tag,m,n)
        HH=combine(H,g)
        for (u,j),d in V.items():
            key=(mapx(add(pw,u)),j,(col,HH))
            put(out[tag,par],key,q*d)
    return {i:{k:v for k,v in t.items()if v}for i,t in out.items()if any(t.values())}
if __name__=='__main__':
    install(870)
    for k in (3,2):
        t0=monotonic()
        S=rows(k)
        print(k,len(S),Counter((w[4],w[5])for i,r,w,c in S),flush=True)
        A=compact(k)
        for key,v in A.items():print(key,len(v),min(q.val()for q in v.values()),flush=True)
        print('time',monotonic()-t0,flush=True)
