"""All-colour simultaneous triple-collinear leading term, no strong ordering."""
from v9face import *
from math import prod
T=fmpq_mpoly_ctx.get(('u','v','a','b','c','x','y','H','J','K','e'))
u,v,a,b,c,x,y,H,J,K,e=T.gens()
O=T.constant(0);I=T.constant(1)
s=a+b+c;z=1-x-y;m=2-2*e
args=(a,b,x*H,x*J+u,c,y*H,y*J+v,z*H,z*J-u-v,K)
zero={i:0 for i in range(5)}
face=[p.subs(zero) for p in args]
def wt(t):return t[0]+t[1]+2*sum(t[2:5])
def jet(p,n):
    return T.from_dict({t:w for t,w in p.terms() if wt(t)==n})
@lru_cache(None)
def mass(q):
    if q>=32:return sum(f for j,f in enumerate((x,y,z)) if (q-32)>>j&1)
    r=sum(w for (i,j),w in zip(edges,args) if q>>i&1 and q>>j&1)
    return r if q<=7 else r.subs(zero)
@lru_cache(None)
def shifts(q):
    r=sum(w for (i,j),w in zip(edges,args) if q>>i&1 and q>>j&1)
    return jet(r,1),jet(r,2)
def reduce1(r):
    for d in sorted(set(q for E in r for q in E),key=lambda w:-len(mass(w))):
        temp=defaultdict(lambda:defaultdict(lambda:O))
        for E,N in r.items():
            if N:temp[tuple(q for q in E if q!=d)][E.count(d)]+=N
        r=defaultdict(lambda:O)
        for E,A in temp.items():
            j=max(A);v0=sum((q*mass(d)**(j-k) for k,q in A.items()),O)
            if not v0:continue
            while j and not v0%mass(d):j-=1;v0=v0/mass(d)
            r[tuple(sorted(E+(d,)*j))]+=v0
    return r
def clear(r):
    M=Counter()
    for E in r:M|=Counter(E)
    log('clear',len(r),M,sum(map(len,r.values())))
    for d,k in sorted(M.items(),key=lambda v:len(mass(v[0]))):
        u0=defaultdict(lambda:O)
        for E,p in r.items():
            if p:u0[tuple(i for i in E if i!=d)]+=p*mass(d)**(k-E.count(d))
        r=u0
    return r.get((),O),prod((mass(q)**j for q,j in M.items()),start=I)
def extract(raw):
    tab=defaultdict(lambda:defaultdict(lambda:O))
    for (col,j,E),p in raw.items():
        F=tuple(k for k in E if k<=7)
        if len(F)<2:continue
        n=2*(len(F)-2)
        if not n:
            t=p.compose(*face)
            if t:tab[col][E]+=e**j*t
            continue
        p=p.compose(*args)*e**j
        D=[q for q in E if q>7]
        tab[col][E]+=jet(p,n)
        for i,q in enumerate(D):
            l,r=shifts(q)
            if n==4:assert not l
            tt=r*jet(p,n-2)
            if l:tt+=l*jet(p,n-1)
            if tt:tab[col][tuple(sorted(E+(q,)))]-=tt
            for w in D[i:]:
                g,h=shifts(w)
                t=(l*g if n==2 else r*h)*jet(p,0)
                if t:tab[col][tuple(sorted(E+(q,w)))]+=t
    return tab
def avg(p):
    A=4*x*(a+b-x*s)*J*K
    B=4*y*(a+c-y*s)*J*K
    G=2*(x*(a+c)+y*(a+b)-2*x*y*s-a)*J*K
    M={(0,0):H**2*m*(m+2),(2,0):A*H*(m+2),(0,2):B*H*(m+2),(1,1):G*H*(m+2),
        (4,0):3*A*A,(0,4):3*B*B,(3,1):3*A*G,(1,3):3*B*G,(2,2):A*B+2*G*G}
    return sum((p.subs({0:0,1:0})*v if i+j==0 else T.from_dict({(0,0)+k[2:]:w for k,w in p.terms() if k[:2]==(i,j)})*v for (i,j),v in M.items()),O),M[0,0]
def factor(r):
    t=defaultdict(lambda:O)
    for E,p in r.items():
        a=[]
        for d in E:
            if 8<d<23 and d!=15:a.extend([15 if d<16 else 23,32+(d%8)])
            else:a.append(d)
        t[tuple(sorted(a))]+=p
    r=reduce1(t)
    for q in (25,26,28,27,29,30):
        sub={E:r.pop(E) for E in list(r) if q in E}
        if not sub:continue
        M=Counter()
        for E in sub:M|=Counter(E)
        for d,k in sorted(M.items(),key=lambda v:len(mass(v[0]))):
            u0=defaultdict(lambda:O)
            for E,p in sub.items():
                if p:u0[tuple(i for i in E if i!=d)]+=p*mass(d)**(k-E.count(d))
            sub=u0
        v0=sub.get((),O)
        if not v0:continue
        for d in list(M):
            while M[d] and not v0%mass(d):v0=v0/mass(d);M[d]-=1
        log('eliminated',q,len(v0),+M)
        r[tuple(sorted(M.elements()))]+=v0
    return reduce1(r)
def compute():
    raw=data();log('raw',len(raw))
    tab=extract(raw);out={};log('tab',[(c,len(r)) for c,r in tab.items()])
    for col,r in tab.items():
        t=factor(r)
        p,d=clear(t);g=p.gcd(d);p=p/g;d=d/g
        log('raw',col,len(p),len(d),p.degrees() if p else '-')
        assert not p or max(p.degrees()[:2])<=2
        q,k=avg(p);w=d*k
        g=q.gcd(w);q=q/g;w=w/g
        log('mean',col,len(q),len(w),q.degrees() if q else '-')
        out[col]=dict(raw=[str(p),str(d)],mean=[str(q),str(w)])
    return out
if __name__=='__main__':
    (root/'results/v9triple.json').write_text(json.dumps(compute(),indent=1)+'\n')
