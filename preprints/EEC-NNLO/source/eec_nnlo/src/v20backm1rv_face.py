"""Hard X,Y faces at fixed loop dimension. External endpoint variables are
x=X, y=Y (or with 0<->1) and t. The hard coefficient is taken before any b
series. Rational numerators use y,t,b. The common factor is Gamma(1-b)
Gamma(1+b)^2/Gamma(1+2b)."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_core import *
from v20rvjet_rat import poch
from itertools import combinations, product
from math import factorial as fac,prod
from functools import reduce
from flint import fmpq_mpoly_ctx as Ctx
from v20input import save_lines,ROOT
from pathlib import Path
import v20kernel as ker
import gzip,json,time
CTX=Ctx.get(('Y','t','b'))
Y,t,B=CTX.gens()
ONE=CTX.constant(1);ZERO=CTX.constant(0)
FACT=(1-Y,Y,t,1-t,1-Y*(1-t),1-Y*t)
Z=(0,)*6
def unit(i,j=1):return tuple(int(a==i)*j for a in range(6))
def minus(p,q):return tuple(i-j for i,j in zip(p,q))
def neg(p):return tuple(-v for v in p)
def theta(m):return (m&~3)|((m&1)<<1)|((m&2)>>1)
def change(m,side):return theta(m)if side else m
def qpower(m):
    _,y,_,d,t,h,c,f=masks({m:1})
    return d,y,t,h,c,f
S={m:qpower(m)for m in INDEX}
# S_m(x)=x^e (1-x)^r u^d y^i t^j (1-t)^k C^l D^n
# times (1-x*t/C)^l (1-x*(1-t)/D)^n
D={m:(int(0 in ind),int(2 in ind),*S[m])for m,ind in INDEX.items()}
F1={m:(s,p)for m,s,p in (
    (3,-1,S[3]),(5,-1,S[5]),(9,-1,S[9]),(6,1,S[6]),(10,1,S[10]),
    (12,1,S[12]),(7,-1,unit(3)),(11,-1,unit(2)),(14,1,Z))}
@cache0(4096)
def mon(p):
    return prod((v**k for v,k in zip(FACT,p)if k),start=ONE)
def add_frac(rec,k,p,w):
    if not w:return
    if k in rec:
        q,a=rec[k]
        if p==q:w=w+a
        else:
            r=tuple(map(min,p,q))
            w=w*mon(minus(p,r))+a*mon(minus(q,r))
            p=r
    if w:rec[k]=p,w
    elif k in rec:del rec[k]
def clean(rec):
    for k,(p,a)in rec.items():
        p=list(p)
        for i,f in enumerate(FACT):
            while p[i]<0:
                g,r=divmod(a,f)
                if r:break
                a=g;p[i]+=1
        yield k,tuple(p),a
def binom(m,k):
    return (-1)**k*comb(k-m-1,k)if m<0 else comb(m,k)
@cache
def xyz(a,c,d,r):
    # Taylor coefficient [x^r] of the regular factors.
    out={}
    for i in range(r+1 if c else 1):
        for j in range(r-i+1 if d else 1):
            h=r-i-j
            v=binom(a,h)*binom(c,i)*binom(d,j)*(-1)**r
            if v:add_frac(out,0,(0,0,i,j,-i,-j),ONE*v)
    return out.get(0,(Z,ZERO))
@cache
def shifts(M,k):
    if not k:return (((0,)*len(M),Z,Q(1)),)
    out=defaultdict(Q)
    for i,j in combinations(range(len(M)),2):
        if (f:=F1.get(M[i]^M[j])) is None:continue
        s,p=f
        for u,d,w in shifts(M,k-1):
            a=list(u);a[i]+=1;a[j]+=1
            out[tuple(a),plus(d,p)]-=s*w/k
    return tuple((u,d,q)for (u,d),q in out.items()if q)
def expand(M,waves):
    for (c,L,nu,k),(p,x)in waves.items():
        for u,d,q in shifts(M,k):
            yield (c,L+k,plus(nu,u)),plus(p,d),x*q

@cache
def perm_table(side):
    return tuple(tuple(D[change(m,side)])for m in MASK)
@cache0(2048)
def num(side,a):
    r=(0,)*8
    for w,d in zip(a,perm_table(side)):
        if w:r=tuple(i+w*j for i,j in zip(r,d))
    return r
def plans(e,M):
    for side in (0,1):
        H=tuple(change(m,side)for m in M)
        if not H[-1]&1:continue
        p=(0,2,2,0,0,0,0,0)
        for m in e:p=minus(p,D[change(m,side)])
        if p[0]<0:yield side,H,p
def raw(i):
    e,M,rows=ker.routes('RV')[i]
    plan=tuple(plans(e,M))
    if not plan:return {}
    # Family.P is unrelated to the shifted numerator. Avoid building its jets.
    f=object.__new__(ker.Family);f.e=e;f.M=M;f.rows=rows
    R={};N=len(M)
    for c,j,a,nu,n,w in f.loop_terms():
        if j>4:continue
        L=N-2-(n-sum(nu))//2
        for side,H,p in plan:
            if (a[1]+a[2]+a[5]if side else a[3]+a[4]+a[5])>=-p[0]:continue
            v,g,*d=plus(p,num(side,a))
            m=-1-v
            assert m>=0
            key=(H,c,L,nu,m,g,tuple(d))
            R[key]=R.get(key,ZERO)+w*B**j
    out=defaultdict(dict)
    for (H,c,L,nu,m,g,p),w in R.items():
        if not w:continue
        for k in range(m+1):
            d,q=xyz(g,*p[-2:],m-k)
            if q:add_frac(out[H],(c,L,nu,k),plus(p,d),w*q)
    return out
@cache
def cls(M):
    j=next(i for i,m in enumerate(M)if m&1)
    return tuple(range(j)),tuple(range(j,len(M)))
@cache
def diff(m):
    return S[m|1]
@cache
def divdiff(M,nu,indices,side):
    # Residue [z-lambda_i]^-1 in f(z) / product(z-lambda_j)^(1+nu_j).
    # lambda_i decreases on the left group and increases on the right.
    out=[]
    for i in indices:
        A=[j for j in indices if j!=i]
        for h in product(range(nu[i]+1),repeat=len(A)):
            k=nu[i]-sum(h)
            if k<0:continue
            w=Q((-1)**sum(h),fac(k))
            p=Z
            for j,v in zip(A,h):
                n=1+nu[j]+v
                w*=comb(n-1,v)
                if (j<i)^bool(side):w*=(-1)**n
                p=tuple(x-n*d for x,d in zip(p,diff(M[i]^M[j])))
            out.append((i,k,p,w))
    return tuple(out)
@cache0(4000)
def loop(M,L,nu):
    A,B=cls(M)
    d=sum(1+nu[i]for i in A)-L
    e=sum(1+nu[i]for i in B)-L
    beta=poch(d,1)*poch(e,1)/poch(d+e,2)
    beta*=prod(fac(n)for n in nu)
    h=len(M)-2+sum(nu)
    out={}
    for i,k,p,w in divdiff(M,nu,A,0):
        for j,l,q,v in divdiff(M,nu,B,1):
            m=M[i]^M[j]
            if m==1:continue
            assert m in (3,5,9,7,11,13,15)
            a=h-k-l
            r=tuple(x+y+z*(a-L)for x,y,z in zip(p,q,S[m]))
            put(out,(m,r),beta*((-1)**a*w*v)*poch(L-a,-1))
    return tuple((m,r,x)for (m,r),x in out.items()if x)
def fpoly(P):
    return CTX.from_dict({(0,0,i):x for i,x in enumerate(P.coeffs())if x})
def reduce_matrix(M,waves):
    R={}
    for key,p,w in expand(M,waves):add_frac(R,key,p,w)
    out={}
    for (c,L,nu),p,w in clean(R):
        for m,r,x in loop(M,L,nu):

            d=next(z for z in x.v.coeffs()if z)
            add_frac(out,(c,m,tuple(map(str,(x.v/d).coeffs()))),plus(p,r),w*fpoly(x.u/d))
    return out
def pack(out):
    return [[k,p,[[tuple(map(int,m)),str(q)]for m,q in w.terms()]]for k,p,w in clean(out)]
def unpack(rows):
    for (c,m,d),p,w in rows:
        yield (c,m,tuple(d)),tuple(p),CTX.from_dict({tuple(j):Q(q)for j,q in w})
def merge(tab):
    R={}
    for O in tab:
        for k,p,w in O:add_frac(R,k,p,w)
    return R
def fold(D):
    out={};dens={}
    for (c,m,d)in D:
        p=P(list(map(Q,d)))
        q=dens.get((c,m),P([1]))
        dens[c,m]=q*(p//p.gcd(q))
    for (c,m,d),(p,w)in D.items():
        z=dens[c,m];g=z//P(list(map(Q,d)))
        add_frac(out,(c,m,tuple(map(str,z.coeffs()))),p,w*fpoly(g))
    return out
def select(start,end):
    out=defaultdict(dict);now=time.monotonic()
    size=0
    for i in range(start,end):
        for M,wave in raw(i).items():
            for k,(p,w)in wave.items():add_frac(out[M],k,p,w)
        if (i+1)%20==0:print(i+1,len(out),sum(len(o)for o in out.values()),round(time.monotonic()-now,2),flush=True)
    print('wave',sum(len(o)for o in out.values()),round(time.monotonic()-now,2),flush=True)
    all={}
    for k in sorted(out):
        U=out.pop(k)
        d=reduce_matrix(k,U)
        size+=len(d)
        for a,(p,w)in d.items():add_frac(all,a,p,w)
    q=fold(all)
    print('reduced',len(q),size,round(time.monotonic()-now,2),flush=True)
    return q
DST=ROOT/'build/v20backm1rv'
def data(a,b):return DST/f'face_{a}_{b}.json.gz'
def save(a,b):
    DST.mkdir(parents=True,exist_ok=True)
    T=pack(select(a,b))
    data(a,b).write_bytes(gzip.compress(json.dumps(T,separators=(',',':')).encode(),mtime=0))
    print(sum(len(r[-1])for r in T),data(a,b),flush=True)
def read(a,b):
    return unpack(json.loads(gzip.decompress(data(a,b).read_bytes())))
if __name__=='__main__':
    import sys
    a,bend=map(int,sys.argv[1:3]);step=int(sys.argv[3])if len(sys.argv)>3 else bend-a
    for k in range(a,bend,step):
        h=min(k+step,bend)
        if not data(k,h).exists():save(k,h)
