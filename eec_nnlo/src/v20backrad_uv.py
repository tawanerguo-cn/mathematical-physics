"""Ordered rapidity gaps in a measured-leg frame, top RR log residue."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20input import getlines,results,colors,save_lines
from itertools import permutations,combinations,product
from collections import Counter,defaultdict
from functools import lru_cache
import time,json
from math import factorial
from flint import ctx,fmpq as Q
import numpy as np
ctx.threads=1
E=tuple(combinations(range(4),2))
L=((2,3),(3,2))
K=((1,2),)
def mask(i,j):return 2**i+2**j
def ends(m):return (m&-m).bit_length()-1,m.bit_length()-1
def deg(i,j):
    return tuple(int(h<i or h>=j)for h in range(3))
DD=np.array([deg(*e)for e in E],dtype=np.int16)
def shift(e,r):
    o=(0,3,*(r.index(i)+1 for i in (2,3)))
    ei=[tuple(sorted((o[i],o[j])))for i,j in E]
    a=tuple(ei.index(k)for k in E)
    f=tuple(sorted(sum(2**o[k]for k in range(4)if m>>k&1)for m in e))
    return a,f

from flint import fmpq_poly as P
from functools import cache
b=P([0,1]);one=P([1])
# [k1^2,k2^2,k3^2,2k1.k2,2k1.k3,2k2.k3,r,1+r,Y+rX,C]
z=(0,)*10
def plus(*args):return tuple(map(sum,zip(*args)))
def scaled(a,p):return tuple(i*p for i in a)
def diff(a,b):return tuple(i-j for i,j in zip(a,b))
def tag(i):return tuple(int(j==i) for j in range(10))
r=tag(6);s=tag(7);a=tag(8);c=tag(9)
def x(i):return tag(i-1)if 0<i<3 else z
def g(i,j):return tag(3+K.index((i,j)))

@cache
def source(u,m):
    # 32 -> 1+V, 33 -> 1+U. All masks use frame order 0,1,2,3,4.
    if m in (32,33):
        l,h=0,3
        use=[(i,3)for i in range(3)]if m==32 else [(0,j)for j in range(1,4)]
        hasPair=(u==0 and m==32)or(u==2 and m==33)
    else:
        l,h=ends(m)
        use=[(i,j)for i,j in E if mask(i,j)&m==mask(i,j)]
        hasPair=(u,u+1)in use
    d0=deg(l,h)
    rr=diff(r,x(2))if u==2 else r
    lead=x(h)
    if hasPair:
        if h==u+1 and l==u and u==1:lead=c
        elif h==u+1 and l<u:lead=s if u==2 else a
        elif l==u and h>u+1:lead=plus(lead,s)
    terms=defaultdict(Counter)
    for i,j in use:
        e=diff(deg(i,j),d0)
        for n in range(3 if i and j<3 else 1):
            f=[k+n*int(i<=t<j)for t,k in enumerate(e)]
            off=0
            if u<3:off=f[u];f[u]=0
            w=x(j)if n==0 else x(i)if n==2 else g(i,j)
            terms[tuple(f)][plus(w,scaled(rr,off))]+=(-1)**n
    raw=terms.pop((0,)*3)
    if lead==a:expect={x(h):1,plus(r,x(h-1)):1}
    elif lead==c:expect={x(h):1,plus(r,g(l,h)):-1,plus(r,r,x(l)):1}
    elif hasPair and (lead==s or (l==u and h>u+1)):
        expect={x(h):1,plus(r,x(h)):1}
    else:expect={lead:1}
    assert raw==expect,(u,m,lead,raw,expect)
    return lead,tuple((d,diff(y,lead),j)for d,U in terms.items()for y,j in U.items())
def fits(t,b):return all(i<=j for i,j in zip(t,b))
@lru_cache(25000)
def parts(u,m,k,rem,order):
    lead,raw=source(u,m)
    term=tuple((d,y,j)for d,y,j in raw if fits(d,rem))
    start=scaled(lead,k)
    S={((0,)*3,start):one}
    last=Counter({((0,)*3,start):1})
    coef=one
    expo=(-(1 if u==4 else 2)*b+k) if m>=32 else P([k])
    for i in range(1,sum(rem)+1):
        coef=coef*(expo+1-i)/i
        if not coef or not last or not term:break
        U=Counter()
        for (d,y),j in last.items():
            for e,v,l in term:
                D=plus(d,e)
                if fits(D,rem):U[D,plus(y,v)]+=j*l
        last=U
        for key,n in U.items():S[key]=S.get(key,0)+coef*n
    return S

from v20backrad_two import inner,innerG,reduce,jet,gprod,digamma
def D0(u,k):
    T=defaultdict(lambda:P([]))
    for E0,R in getlines('UV'):
        for perm in L:
            if u==1 and perm[0]>perm[1]:continue
            a0,f=shift(E0,perm)
            raw0=np.array([deg(*ends(j))for j in f]).sum(0)-k
            for col,j,yH,w,v0 in R:
                if u==4 and j:continue
                v=tuple(int(yH[l])for l in a0)
                deficit=(raw0-np.array(v)@DD).tolist()
                power=0
                if u<3:power=deficit[u];deficit[u]=0
                if min(deficit)<0:continue
                rem=tuple(deficit)
                rr=diff(r,x(2))if u==2 else r
                V={((0,)*3,scaled(rr,-power)):P([0]*j+[Q(w,v0)])}
                U=Counter({mask(*e):l for e,l in zip(E,v)if l})
                U.subtract(f)
                U.update({32:-k-2,33:-k-2})
                for I,l in U.items():
                    if not l:continue
                    F=parts(u,I,l,rem,k)
                    W=defaultdict(lambda:P([]))
                    for (d,H),j0 in V.items():
                        for (e,m0),n in F.items():
                            d2=plus(d,e)
                            if fits(d2,rem):W[d2,plus(H,m0)]+=j0*n
                    V=W
                for (d,h),j0 in V.items():
                    if d==rem:T[col,h]+=j0
    return {d:y for d,y in T.items()if y}
def comp(u,k):
    from v20backrad_ib import polyXY
    A=defaultdict(lambda:P([]))
    for (col,h),q in D0(u,k).items():
        x,y,z,l,t,j,r,p,a,c=h
        assert z==t==j==0
        assert x+y+l+a+c==-k
        for (xx,yy),w in polyXY(l,0,0).items():
            if u==2 and x+xx<0 and y+yy>=0:
                A[col,'D',x+xx,y+yy,r,p]+=q*w;continue
            for tag,n in reduce(x+xx,y+yy,r,p,a,c).items():A[(col,*tag)]+=q*w*n
    return {d:y for d,y in A.items()if y}
def dg(x,y):
    # beta^2 times derivative in -y of G(-x,-y).
    X=-x;Y=-y
    if Y>0:
        d=-digamma(1-Y,1)+digamma(X+Y-1,-1)-digamma(Y,0)+digamma(2-X-Y,2)
        return jet(innerG(X,Y)*d)
    return gprod(2,[(1-X,1),(1-Y,1),(X+Y-1,-1)],[(X,0),(2-X-Y,2)])*((-1)**(-Y)*factorial(-Y))
def run():
    from v20backrad_two import rf
    top={};nxt={}
    for k in (2,1):
        top[k]=[P([])for i in range(3)]
        nxt[k]=[P([])for i in range(3)]
        for u in (0,1,2,3,4):
            for (col,tag,x,y,r,p),q in comp(u,k).items():
                if u==4:nxt[k][col]-=b*q[1]*innerG(-x,-y)[0]/2;continue
                if u==3:top[k][col]+=jet(q*innerG(-x,-y)*(1-b)/4);continue
                if tag=='D':v=P([])
                else:v=inner(tag,x,y,r,p,u in (0,2))[0]
                if u==2 and r<=0:v+=jet(dg(x,y)*rf(2*b-p,-r)*Q((-1)**(-r),factorial(-r)))
                nxt[k][col]-=jet(q*v*(1-b)/2)
        print(k,top[k],nxt[k])
    return top,nxt

def reference():
    import gzip
    from v20backrad_two import jet
    data=json.loads(gzip.decompress((results/'v20backuv.json.gz').read_bytes()))
    R=json.loads((results/'v20backfan_uvfour.json').read_text())
    out={}
    for k in (2,1):
        for wt in (3,2):
            rows=[P([])for _ in range(3)]
            for j,c,l,ltr,q in data['rows']:
                if ltr or l!=wt+j or l>3:continue
                for i,col in enumerate(('G_F','G_A','D_q')):
                    v=Q(1)if c==col else Q(1)if c=='E_0' and i==0 else Q(-1,2)if c=='E_0' and i==1 else 0
                    rows[i]+=P([0]*l+[v*Q(q[2-k])])
            for i,f in enumerate(rows):
                if k==1:
                    num,den=R['rational'][i]
                    A=P(list(map(Q,num)));B=P(list(map(Q,den)))
                    if A:
                        assert B[0]==B[1]==0 and len(B)>2
                        n=next(j for j in range(len(B))if B[j])
                        assert n<=3
                        m4=Q(0)
                        if n==wt:m4=A[0]/B[n]
                        if n==wt+1:m4=A[1]/B[n]-A[0]*B[n+1]/B[n]**2
                        f-=P([m4*4**j/factorial(j)for j in range(4)])
                g=f*P([Q((-2)**j,factorial(j))for j in range(4)])
                e=-6*g[3]
                out[k,wt,i]=g[2]-e/2,g[1]+e
                print(k,wt,i,out[k,wt,i])
    return out

def verify():
    top,nxt=run()
    ref=reference()
    out=[]
    for k in (2,1):
        for wt in (3,2):
            for i in range(3):
                A,B=top[k][i],nxt[k][i]
                if k==1:
                    A=A+(5+4*b)*top[2][i]
                    B=B+(5+4*b)*nxt[2][i]
                p=(A[3-wt],B[3-wt])
                assert p==ref[k,wt,i]
                out.append([k,wt,i,*map(str,p)])
    return out
if __name__=='__main__':
    records=verify()
    (results/'v20backrad_uv.json').write_text(json.dumps(records,indent=1)+'\n',encoding='utf8')

