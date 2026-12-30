"""Single-scale, exact projection of the CF^2 f local matching term,
including E20 and E11, by two tangential endpoint reductions.
q = i sqrt(z/(1-z)), G(0;q) = log(q/i); all coefficients rational.
"""
from fractions import Fraction as Q
from functools import lru_cache as cache
from itertools import permutations,product
from collections import Counter,defaultdict
from pathlib import Path
from math import factorial,comb,lcm,gcd
import json,time
from amplitude_qqg import terms_for,deltas
from amplitude_gpl import FACT,choose
ROOT=Path(__file__).resolve().parents[1]
# Linear combination of words, pi^2 and zeta(3)
U=((),0,0)
ONE={U:Q(1)}
PI2={((),1,0):Q(1)}
Z3={((),0,1):Q(1)}
def add(x,y,c=1):
    if not c:return x
    for k,v in y.items():
        n=x.get(k,0)+c*v
        if n:x[k]=n
        elif k in x:del x[k]
    return x
def sumw(*pairs):
    out={}
    for c,a in pairs:add(out,a,c)
    return out
def pref(p,x):
    return {((p,)+w,k,l):v for (w,k,l),v in x.items()}
@cache(None)
def shuffle(a,b):
    if not a or not b:return {a+b:1}
    d={}
    for h,x,y in ((a[0],a[1:],b),(b[0],a,b[1:])):
        for w,v in shuffle(x,y).items():
            v0=(h,)+w
            d[v0]=d.get(v0,0)+v
    return d
def mult(x,y):
    d={}
    for (w,k,l),v in x.items():
        for (s,i,j),a in y.items():
            for t,h in shuffle(w,s).items():
                key=t,k+i,l+j
                d[key]=d.get(key,0)+h*a*v
    return {k:v for k,v in d.items() if v}
def power(x,n):
    r=ONE
    for _ in range(n):r=mult(r,x)
    return r
def factpow(x,n):return add({},power(x,n),Q(1,factorial(n)))
# G at one for 0/1 words, tangential defaults. Valid through weight 4.
@cache(None)
def reg(w):
    if not w:return ONE
    if w[0]==1 or w[-1]==0:
        x,y=((1,),w[1:]) if w[0] else ((0,),w[:-1])
        terms=shuffle(x,y)
        return sumw(*[(-Q(c,terms[w]),reg(t)) for t,c in terms.items() if t!=w])
    lut={(0,1):add({},PI2,-Q(1,6)),(0,0,1):add({},Z3,-1),(0,1,1):Z3,
         (0,0,0,1):add({},mult(PI2,PI2),-Q(1,90)),
         (0,0,1,1):add({},mult(PI2,PI2),Q(1,360)),
         (0,1,0,1):add({},mult(PI2,PI2),Q(1,120)),
         (0,1,1,1):add({},mult(PI2,PI2),-Q(1,90))}
    return lut[w]
# Fixed q alphabet {0,+1,-1}. z=-q²/(1-q²)
@cache(None)
def hpl(w,flip=False):
    if not w:return ONE
    if flip: # G(w;1-z) from oriented path 1->z times 0->1
        return sumw(*[(1,mult(hpl(tuple(1-a for a in w[:j])),reg(w[j:]))) for j in range(len(w)+1)])
    low=hpl(w[1:])
    return sumw((2 if w[0]==0 else 0,pref(0,low)),(-1,pref(1,low)),(-1,pref(-1,low)))
# At the origin t=0, the pair of small coordinates scale as t*z, t*(1-z).
def hsum(w,f,kind):
    # pullback: z/(1-z) for 0 and -1 letters, or inverted 1-y end
    d={}
    options=[[(0,1),(1,-1)] if v==0 else [(1,-1)] for v in w] if kind==0 else [
      [(0,-1)] if v==1 else [(0,-1),(1,1)] for v in w]
    for term in product(*options):
        tup=tuple(a for a,c in term)
        m=(-1)**sum(c<0 for a,c in term)
        add(d,hpl(tup,f),m)
    return d
@cache(None)
def lower(w,f):
    # t*y at the origin, -w denominator of scale t*(1-y)
    # small upper endpoint a=y/(y+w); GPL letters 0 and -1
    l=hpl((0,),not f)
    out={}
    for k in range(len(w)+1):
        if k and w[-k]:break
        add(out,mult(hsum(w[:len(w)-k],f,0),factpow(l,k)))
    return out
@cache(None)
def upper_g(w,f):
    # y->1, w_special=t*lambda. kinematic f means lambda is z or 1-z.
    # Chen split at delta,1-delta, formally set all log(delta),log(t) to 0.
    l=hpl((0,),f)
    def near_zero(t):
        if any(j in (1,2) for j in t):return {}
        top={}
        for k in range(len(t)+1):
            if k and t[-k]:break
            options=[[(0,1),(1,-1)] if v==0 else [(1,-1)] for v in t[:len(t)-k]]
            for term in product(*options):
                a=tuple(b for b,c in term)
                signs=(-1)**sum(c<0 for b,c in term)
                for j in range(len(a)+1):
                    if j and a[j-1]!=1:break
                    add(top,mult(reg(a[j:]),mult(factpow(l,j),factpow(l,k))),signs)
        return top
    def near_one(t):
        if any(j in (0,3) for j in t):return {}
        top={}
        for k in range(len(t)+1):
            add(top,mult(hsum(t[:len(t)-k],f,1),factpow(l,k)))
        return top
    ans={}
    for i in range(len(w)+1):
        a=near_one(w[:i])
        for j in range(i,len(w)+1):
            b=reg(tuple(int(x in (1,2)) for x in w[i:j]))
            c=near_zero(w[j:])
            add(ans,mult(mult(a,b),c))
    return ans
@cache(None)
def initial(hg,perm):
    h,g=hg
    i,j,k=perm
    if j==2: # w->1
        if any(a in (1,3) for a in g):return {}
        return mult(reg(h),hpl(tuple(int(t==2) for t in g),i==1))
    if any(h):return {}
    b=factpow(hpl((0,),j==1),len(h))
    if i==2:g0=upper_g(g,j==1)
    else:
        if any(a in (1,2) for a in g):return {}
        g0=lower(g,i==1)
    return mult(b,g0)
# Laurent monomials q^i(q-1)^j(q+1)^k, constants carried by rational numbers
def atom(a,b,c,n=1):return {(a,b,c):Q(n)} if n else {}
M1=atom(0,0,0)
def prod(x,y):
    d={}
    for (i,j,k),v in x.items():
        for (a,b,c),r in y.items():
            g=(i+a,j+b,k+c)
            d[g]=d.get(g,0)+v*r
    return {k:v for k,v in d.items() if v}
def powm(x,n):
    if n==0:return M1
    if not x:
        assert n>0
        return {}
    (e,c),=x.items()
    return {tuple(n*i for i in e):c**n}
# t poles 0,1,1-1/q^2,1-1/q,1+1/q
DIFF={(0,0):{},(1,0):M1,(2,0):atom(-2,1,1),(3,0):atom(-1,1,0),(4,0):atom(-1,0,1),
      (2,1):atom(-2,0,0,-1),(3,1):atom(-1,0,0,-1),(4,1):atom(-1,0,0),
      (3,2):atom(-2,1,0,-1),(4,2):atom(-2,0,1),(4,3):atom(-1,0,0,2)}
for (i,j),v in list(DIFF.items()):DIFF[j,i]=add({},v,-1)
for i in range(5):DIFF[i,i]={}
FACTORS=(M1,atom(-2,0,0),atom(0,0,0,-1),atom(0,0,0,-1),DIFF[2,0],M1)
@cache(None)
def primitive(w):
    """Reg G(lambda_w;1) in fixed GPLs. Endpoint equals pole 1."""
    if not w:return ONE
    out={} if any(k>1 for k in w) else reg(w).copy()
    for i,q in enumerate(w):
        a=w[i-1] if i else 1
        b=w[i+1] if i+1<len(w) else 0
        for v,r in [(a,1),(b,-1)]:
            if v==q:continue
            e=next(iter(DIFF[v,q]))
            for p,j in zip((0,1,-1),e):
                if j:add(out,pref(p,primitive(w[:i]+w[i+1:])),j*r)
    return out
@cache(None)
def partial(e):
    out={}
    for a in range(-1,5):
        n=sum(e)+1 if a==-1 else -e[a]
        if n<=0:continue
        cs=[M1]
        for b,r in enumerate(e):
            if b==a or not r:continue
            coef=[]
            for k in range(n):
                g=powm(DIFF[max(a,0),b],k if a==-1 else r-k)
                coef.append(add({},g,choose(r,k)))
            cp=[{} for _ in range(n)]
            for k in range(n):
                for l in range(min(len(cs),k+1)):
                    add(cp[k],prod(cs[l],coef[k-l]))
            cs=cp
        for k,v in enumerate(cs):
            if v:out[a,n-k-1 if a==-1 else k-n]=v
    return out
@cache(None)
def source(exp):
    scale=add({},powm(DIFF[2,0],3),Q(1,8))
    for k,n in zip(FACTORS,exp):scale=prod(scale,powm(k,n))
    e=tuple(b+sum(q*f[k] for q,f in zip(exp,FACT)) for k,b in enumerate((2,2,-3,0,0)))
    assert e[0]>=0 and e[1]>=0,e
    return {k:prod(scale,v) for k,v in partial(e).items()}
@cache(None)
def propagate(a,n,b):
    e=[0]*5
    e[b]-=1
    e[max(a,0)]+=n
    return partial(tuple(e))

@cache(None)
def conn(hg,perm):
    d=Counter()
    for low,k,c in deltas(hg):
        assert k<6
        for j,n in enumerate(FACT[perm[k%3]+3*(k//3)]):
            if n:d[j,low]+=c*n
    return [(a,b,c) for (a,b),c in d.items() if c]

@cache(None)
def value(tword,hg,perm):
    """Reg int dt G(h;w) G(g;y), prepending integration letters in tword."""
    out=mult(primitive(tword),initial(hg,perm))
    for j,low,c in conn(hg,perm):add(out,value(tword+(j,),low,perm),c)
    return out

def tensoradd(out,beta,F,c=1):
    for k,r in F.items():add(out[k],beta,c*r)
def merge(out,beta,F,c=1):
    for k,r in F.items():add(out[k],prod(beta,r),c)

@cache(None)
def intpf(a,n,hg,perm):
    if n==-1:
        return {k:atom(0,0,0,c) for k,c in value((a,),hg,perm).items()}
    m=n+1
    b0=powm(DIFF[0,max(a,0)],m)
    b1=add({},powm(DIFF[1,max(a,0)],m))
    add(b1,b0,-1)
    out=defaultdict(dict)
    tensoradd(out,b1,value((),hg,perm),Q(1,m))
    for j,low,c in conn(hg,perm):
        if b0:merge(out,b0,intpf(j,-1,low,perm),Q(c,m))
        for (i,h),beta in propagate(a,m,j).items():
            merge(out,beta,intpf(i,h,low,perm),Q(-c,m))
    return {k:v for k,v in out.items() if v}

def inp(*ex,h=(),g=(),p2=0,z3=0):
    assert len(ex)<=6
    return {(ex+(0,)*(6-len(ex)),(h,g),p2,z3):Q(1)}
def times(*args):
    x=inp()
    for y in args:
        d=defaultdict(Q)
        for (e,(h,g),p,z),c in x.items():
            for (f,(hh,gg),pp,zz),r in y.items():
                u=tuple(a+b for a,b in zip(e,f))
                for H,k in shuffle(h,hh).items():
                    for G,l in shuffle(g,gg).items():
                        d[u,(H,G),p+pp,z+zz]+=r*c*k*l
        x={k:v for k,v in d.items() if v}
    return x
def channels():
    # variables y,w,S=1-y-w and 1-y,1-w,1-S
    T=sumw((1,inp(1,-1)),(1,inp(-1,1)),(2,inp(-1,-1,1)))
    LS=sumw((1,inp(h=(1,))),(1,inp(g=(2,))))
    L=sumw((1,inp(h=(0,))),(1,inp(g=(0,))))
    Li2=sumw((-1,inp(g=(3,2))),(-1,inp(h=(1,),g=(3,))),(-1,inp(h=(0,1))))
    H=sumw((-3,times(T,LS)),(4,inp(0,0,1,0,0,-1)),(8,times(LS,inp(0,0,1,0,0,-1))),
           (4,times(LS,inp(0,0,2,0,0,-2))))
    for flip in (0,1):
        def X(a,b,s=0,c=0,d=0):
            return inp(b,a,s,d,c) if flip else inp(a,b,s,c,d)
        def G(*letters):
            return inp(h=letters) if flip else inp(g=letters)
        R=sumw((1,times(LS,G(0))),(1,Li2),(-1,G(1,0)))
        hr=sumw((-1,X(-1,0,0,1)),(1,X(0,0,1,0,-1)),
                (1,times(G(0),sumw((1,X(1,0,1,-2)),(4,X(0,0,1,-1)),(1,X(1,0,0,-1))))),
                (2,times(R,sumw((2,X(0,-1,1)),(1,X(1,-1)),(-1,T)))))
        add(H,hr)
    D=sumw((1,times(T,sumw((Q(1,6),times(inp(p2=1),LS)),(Q(146,27),LS),(Q(8,3),L),
                   (-Q(7,18),inp(p2=1)),(Q(37,9),inp(z3=1)),(-Q(5867,324),inp())))),
           (-Q(1,3),times(H,L)))
    out={name:add({},v,-2) for name,v in dict(A=T,logS=times(T,LS),logS2=times(T,LS,LS),H0=H,extra=D).items()}
    for ch in ('E20','E11'):
        d={}
        for e,hg,c,p2,z3 in terms_for(ch):add(d,{(e,hg,p2,z3):c},-4)
        out[ch]=d
    return out

def canonical(x):
    if not x:return None
    den=[max(0,-min(u[j] for u in x)) for j in range(3)]
    num=[Q(0)]*(1+max(sum(k) for k in x)+sum(den))
    for e,c in x.items():
        i,j,k=(a+b for a,b in zip(e,den))
        for m in range(j+1):
            for n in range(k+1):
                num[i+m+n]+=c*comb(j,m)*comb(k,n)*(-1)**(j-m)
    while num and not num[-1]:num.pop()
    if not num:return None
    for j,k in enumerate([0,1,-1]):
        while den[j]:
            new=list(num)
            for u in range(len(new)-1,0,-1):new[u-1]+=k*new[u]
            if new[0]:break
            den[j]-=1
            num=new[1:]
    l=lcm(*(c.denominator for c in num))
    return [den,l,[int(i*l) for i in num]]

def reduce_channel(expr):
    out=defaultdict(dict)
    for perm in permutations(range(3)):
        for (ex,hg,p2,z3),c in expr.items():
            assert len(hg[0])+len(hg[1])+2*p2+3*z3<=3
            rotated=tuple(ex[perm.index(j%3)+3*(j//3)] for j in range(6))
            for (a,n),beta in source(rotated).items():
                for (word,i,j),v in intpf(a,n,hg,perm).items():
                    add(out[word,p2+i,z3+j],prod(beta,v),c)
    vals=[]
    for (word,i,j),v in sorted(out.items()):
        poly=canonical(v)
        if poly:vals.append([word,i,j,*poly])
    return vals
def run():
    data={}
    for name,d in channels().items():
        t=time.monotonic()
        data[name]=reduce_channel(d)
        print(name,len(d),len(data[name]),'time',round(time.monotonic()-t,2),flush=True)
    (ROOT/'data/loc3_exact.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':run()
