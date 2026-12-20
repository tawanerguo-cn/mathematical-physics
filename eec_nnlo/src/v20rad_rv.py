"""Projected Gram, projective one-loop, and boundary divisors in four-body kinematics."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20radloop import *
from v20radsearch import *
@lru_cache(None)
def chart(k):
    z,x,y,u,v=arena(5).gens();one=arena(5).constant(1)
    if k<25:return frames(k),tuple([sum(frames(k))]if k in (2,4)else [])
    T=k-25;w,r=divmod(T,16)
    X,Y,H=(x,y,one)
    if w==1:X,Y,H=x*(1-z*x),1-x-y,1-z*x
    if w==2:X,Y,H=x*(1-z*x),(1-x)*y,1-z*x
    if w==3:X,Y,H=1-x-y,y*(1-z*y),1-z*y
    if w==4:X,Y,H=(1-y)*x,y*(1-z*y),1-z*y
    if w==5:X,Y,H=x,1-x-y,one
    if w==6:X,Y,H=x*y,(1-x)*y,one
    if w==7:X,Y,H=x*(1-y),y,one
    if w==8:X,Y,H=x,(1-x)*y,one
    if w==9:X,Y,H=x,one,y
    if w==10:X,Y,H=one,x,y
    if w==11:X,Y,H=x,one-x,y
    h=z*X*Y
    a=u*(H**2,X*H,h,X*H-h)[r%4]
    W=v*(H**2,X*H,Y*H-h,(X+Y)*H)[r//4]
    T=(h,a,X*H-h-a,W-h-a,Y*H-W+a,H**2-(X+Y)*H+h)
    extra=[H,X,Y,X*H-h if r%4==3 else one,Y*H-h if r//4==2 else one,(X+Y)if r//4==3 else one]
    return T,tuple(extra)
@lru_cache(None)
def divisor(k,mask):
    T,extra=chart(k)
    if mask==0:return frozenset(p for f in extra+(gram4(T),)for p in factors(key(f)))
    g=sum((t for t,j in zip(T,(3,5,9,6,10,12))if j&mask==j),arena(5).constant(0))
    return factors(key(g))
@lru_cache(None)
def universal(M):
    # Use generic independent Mandelstam variables first for reuse.
    D=free()
    return tuple({key(f)for B,h,f in minors(D,M)})
@lru_cache(20000)
def transform(k,p):
    T,extra=chart(k)
    g=poly(p).compose(*T,ctx=arena(5))
    assert g
    return factors(key(g))
@lru_cache(None)
def loop(k,M):
    return frozenset(p for P in universal(M)for p in transform(k,P))
def hv(k,e,m):
    K=divisor(k,0)|loop(k,m)
    for j in e:K|=divisor(k,j)
    return K
def perm(m,p):
    return sum(1<<p[i]for i in range(4)if 1<<i&m)
s4=((0,1,2,3),(1,0,2,3),(0,1,3,2),(1,0,3,2))
def variant(e,M,u):
    p=s4[u]
    m=tuple(perm(w,p)for w in M)
    ge=tuple(sorted(perm(w,p)for w in set(e)))
    return ge,min(m,tuple(w^m[-1]for w in m[::-1]))
def candidates(K,w=16):
    out=[]
    for ax in [(3,4,1,2),(3,4,2,1),(4,3,1,2),(4,3,2,1)]:
        last=K
        for i in ax:
            a,b,c=cost(last,i)
            if a>=5 or b>24 or c>500:break
            try:last=project(last,i,w)
            except Heavy:break
        else:
            t=roots(last)
            out.append((ax,t))
    return out
def attempt(e,m,ks):
    allorders=[]
    for k in ks:
        for u in range(4):
            E,M=variant(e,m,u);K=hv(k,E,M)
            for ax,t in candidates(K):
                yield k,u,ax,t
def survey(ks=(0,5),ids=None):
    saved={};n=Counter();t0=time.monotonic()
    for i,(e,m,v)in enumerate(getlines('MRV')):
        if ids and i not in ids:continue
        tag=min(variant(e,m,u)for u in range(4))
        if tag not in saved:saved[tag]=minimal(attempt(e,m,ks))
        ans,rows=saved[tag]
        n[len(m),('miss'if ans is None else 'unit'if not ans else 'some')]+=1
        if ids or not i%100:print(i,len(saved),round(time.monotonic()-t0,2),n if not ids else (ans,rows),flush=True)
    print('final',len(saved),n)
if __name__=='__main__':survey((0,5,1,2,35),list(map(int,sys.argv[1:])))

