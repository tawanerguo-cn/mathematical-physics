"""One first-order recurrence per full colour in 20 RR m=1 groups.
The original Gamma reduction is used as a symbolic map of affine indices.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen625 import *
import v20rthree_gamma as G
from typing import NamedTuple
from time import monotonic
from flint import fmpz_mpoly_ctx
compact=(3,20,29,154,169,536,599,625)
def admissible(g):
    """A single spectator pair, one shared mass, and a single joint Schwinger sum."""
    e=tuple(sorted(set(g['masks'])-{3}))
    p=set(i&28 for i in e if (i&28).bit_count()==2)
    joints=sorted(set((i&3)+4*int((i&28).bit_count()==2)for i in e)&{3,5,6})
    gamma=[i for i in e if i&3==3]
    if len(p)!=1 or max(e)>=28 or len(joints)>1 or len(gamma)!=1:return
    P=next(iter(p));h,=gamma
    if h&28!=P and h&P:return
    ctx0=fmpz_mpoly_ctx.get(tuple('t'+str(k)for k in range(2+len(e))))
    r,s,*m=ctx0.gens()
    t=dict(zip(e,m));u={2:r,3:s,4:ctx0.constant(1)};R=sum(u.values())
    D,T,V=angular(u,t,(0,)*10)
    F=[R+sum(x*y for mask,x in t.items()for leg,y in u.items()if mask>>a&1 and mask>>leg&1) for a in (0,1)]
    assert T==D*prod(F)
    for a,y in enumerate(F):
        if V==R*D*y*t[h]:
            return dict(id=g['id'],masks=g['masks'],k=g['k'],pair=P,s=(h&28).bit_count(),
                        shared=h,side=a,joints=joints,records=g['records'])
def catalog():
    found=[z for g in data()if (z:=admissible(g))]
    assert len(found)==20 and set(compact)<=set(g['id']for g in found)
    doc=dict(source_sha256=sha(source),groups=found,records=sum(g['records']for g in found))
    save(results/'v20rhardgen20.json',doc)
    return [g['id']for g in found]
class Gamma(G.Gamma):
    def __init__(self,i,ext,rows,col,top=0):
        assert admissible(data()[i])
        self.e,self.pair,self.gauge=G.geometry(ext)
        self.tpl=G.Template(ext,rows,col,self.gauge)
        self.top=top;self.i=i;self.col=col
        self.gamma=lru_cache(None)(G.gamma_int)
@lru_cache(None)
def monomial(r):
    return r[0]*N+r[1]*b+r[2]
def combine(buckets,den):
    # Factor common shifted linear forms before expanding the polynomial sum.
    norm=prod((monomial(r)**i for r,i in den.items()),start=S.constant(1))
    use=Counter();items=[]
    for key,p in buckets.items():
        if not p:continue
        levels=den+Counter(dict(key));items.append((levels,p));use.update(levels.keys())
    # Infrequent factors are evaluated last, so most Horner nodes share a long prefix.
    rank={r:i for i,(r,_)in enumerate(use.most_common())}
    trie={}
    for levels,p in items:
        d=trie
        for r in sorted(levels,key=rank.get):
            for _ in range(levels[r]):d=d.setdefault(r,{})
        d[None]=d.get(None,0)+p
    def visit(d):
        v=d.get(None,S.constant(0))
        for key,h in d.items():
            if key is not None:v+=monomial(key)*visit(h)
        return v
    answer=visit(trie)
    divisor=norm.gcd(answer)
    return answer//divisor,norm//divisor
class Aff(NamedTuple):
    slope:int
    offset:int
    def __add__(a,t):
        return Aff(a.slope+t.slope,a.offset+t.offset)if isinstance(t,Aff)else Aff(a.slope,a.offset+t)
    __radd__=__add__
    def __neg__(a):return Aff(-a.slope,-a.offset)
    def __sub__(a,t):return a+(-t)
    def __rsub__(a,t):return (-a)+t
def collapse(tpl,pair,gauge):
    # Label detector moments by affine forms in the coefficient number N.
    E=tpl.e;k=tpl.k
    z0,val=next(iter(tpl.v0.terms()))
    assert val==1 and sum(z0)==1
    pos=tuple(z0).index(1);mask=sorted(set(E))[pos-2]
    assert pos>=2 and mask&3==3
    v=1 if (mask&28).bit_count()==1 else 2
    a0,b0,d0,r0=tpl.removed
    assert a0+b0==1 and r0==d0==1
    buckets=defaultdict(lambda:S.constant(0));den=Counter();terms=0
    correction=defaultdict(lambda:defaultdict(lambda:S.constant(0)))
    T=Aff(1,0)
    for (j,i,l,t),P in tpl.table.items():
        r=T-j
        A=T+3-k+i-(r if a0 else 0)
        B=T+3-k+l-(r if b0 else 0)
        D=1+t+j
        p=prod((N-h for h in range(j)),start=S.constant(1))*Q(1,factorial(j)*tpl.norm)
        poly=defaultdict(dict)
        for q,y in P.terms():
            assert not any(q[tpl.dim:-2])
            poly[tuple(map(int,q[:tpl.dim]))][tuple(map(int,q[-2:]))]=y
        for key,words in poly.items():
            # Derive the affine Gamma arguments from the energy Beta and the A,B,D simplex.
            levels=Counter(E)
            for h,s in zip(sorted(levels),key[2:]):levels[h]+=s
            levels[mask]=r+levels[mask]
            deg=[A,B,D];sums=Counter();ang=Counter()
            g=Counter({(1,2,3-k):1,(0,2,3):-1,(1,0,1):-1})
            for h,w in levels.items():
                sums[(h&3)+(4 if (h&28)==pair else 0)]+=w
                ang[h&28]+=w
                g[(w.slope,0,w.offset)if isinstance(w,Aff)else (0,0,w)]+=1
            I,J=[1+key[u]-ang[1<<h]for u,h in enumerate(a for a in (2,3,4)if a!=gauge)]
            W=sum(deg)+2*k-4-r-sum(levels.values())
            H=I+J-ang[pair]
            upper=[(I,1),(J,1),(H,2),(W-H,1),(sum(deg)-sum(levels.values()),5)]
            lower=[(I+J,2),(W,3),*zip(deg,G.SLOPE)]
            U=[t0-sums[1<<idx] for idx,t0 in enumerate(deg)]
            upper.extend(zip(U,G.SLOPE))
            shared=[m for m in (3,5,6)if sums[m]]
            if shared:
                (h,)=shared
                head=sum(U[z]for z in range(3)if h>>z&1)
                sl=sum(G.SLOPE[z]for z in range(3)if h>>z&1)
                upper.append((head-sums[h],sl))
                lower.extend([(head,sl),(sum(U)-sums[h],5)])
            else:lower.append((sum(U),5))
            for sign,H0 in ((1,upper),(-1,lower)):
                for w,s in H0:
                    g[(w.slope,s,w.offset)if isinstance(w,Aff)else (0,s,w)]+=sign
            powers=Counter();z=Counter();f=Q(1)
            for (m,s,h),sign in g.items():
                if not sign:continue
                if s:powers[m,s]+=sign
                shift,q=factors(m,s,h)
                for pos0,h0 in shift.items():z[pos0]+=h0*sign
                f*=q**sign
            powers=Counter({h:f for h,f in powers.items() if f})
            basic=Counter({(1,2):1,(-1,v):1,(1,v+3):-1,(-1,3):-1,(0,1):3,(0,v+3):1,(0,2):-1})
            basic[0,v]-=1
            assert powers==basic,(powers,basic,v,mask)
            z={r0:i0 for r0,i0 in z.items()if i0}
            den|=Counter({p0:-q for p0,q in z.items()if q<0})
            monomial=S.from_dict(words)*p*f
            key1=tuple(sorted(z.items()))
            buckets[key1]+=monomial
            if t0:=max([-h for (m,s,h),k0 in z.items()if m==1 and not s and k0<0]+[-1])+1:
                assert t0<=j
                correction[j][key1]+=monomial
            terms+=1
    n=terms
    P,D=combine(buckets,den)
    initial={}
    for h in range(max(correction,default=0)):
        # Binom(N,j) kills all omitted terms except when a shifted ordinary factorial
        # has a pole. Subtract exactly these exceptional terms before specializing.
        X=defaultdict(lambda:S.constant(0));Y=Counter()
        for j,pieces in correction.items():
            if j<=h:continue
            for key,coeff in pieces.items():
                X[key]+=coeff
                Y|=Counter({r:-k0 for r,k0 in key if k0<0})
        W,H=combine(X,Y)
        A=P*H-W*D;B=D*H
        gcd0=A.gcd(B)
        A=(A//gcd0).subs({'N':h});B=(B//gcd0).subs({'N':h})
        assert B
        if A*D.subs({'N':h})!=B*P.subs({'N':h}):initial[h]=(A,B)
    return P,D,v,n,initial
def check(G0,P,H,s,orders,initial):
    F=Poly([1]);D=Poly([1])
    for i in range(max(orders)+1):
        if i in orders:
            p,h=initial.get(i,(P,H))
            old=G0.solve(i)['b'];d=eval_at(h,i)
            assert d
            now=series(F*eval_at(p,i),D*d)
            if old!=now:
                for h in set(old)|set(now):assert sy.expand(sy.sympify(old.get(h,0))-sy.sympify(now.get(h,0)))==0,(G0.i,G0.col,i,old,now)
        F*=-Poly([1+i,2])*Poly([i,-3])
        D*=Poly([1+i,s+3])*Poly([i,-s])
def encode(P):return [[int(i),int(j),str(y)]for (i,j),y in P.terms()]
def work(ids=compact,saveall=True,resume=False,complete_catalog=False):
    path=results/('v20rhardgen20_full.json'if complete_catalog else 'v20rhardgen8.json')
    start=monotonic();tables=[];total=0
    if resume and path.exists():
        previous=json.loads(path.read_text(encoding='utf8'))
        tables=previous['tables'];total=previous['records']
        ids=tuple(i for i in ids if i not in previous['groups'])
    for i,e,T in G.E.data(ids):
        total+=len(T)
        for c in sorted(set(t[0]for t in T)):
            G0=Gamma(i,e,T,c)
            P,D,s,n,initial=collapse(G0.tpl,G0.pair,G0.gauge)
            orders=sorted(set((0,5))|set(initial))
            check(G0,P,D,s,orders,initial)
            print(i,c,s,n,len(P),len(D),'init',list(initial),round(monotonic()-start,2),flush=True)
            tables.append(dict(i=i,col=c,shift=e.count(3),s=s,num=encode(P),den=encode(D),terms=n,
                               checks=orders,init={i:[encode(A),encode(B)]for i,(A,B)in initial.items()}))
        if saveall and complete_catalog:
            save(path,dict(groups=sorted({r['i']for r in tables}),records=total,tables=tables))
    if saveall and not complete_catalog:
        save(path,dict(groups=sorted({r['i']for r in tables}),records=total,tables=tables))
    return tables
if __name__=='__main__':
    import sys
    supported=catalog()
    if sys.argv[1:]==['--all']:work(supported,resume=True,complete_catalog=True)
    elif sys.argv[1:]==['--catalog']:print(supported)
    elif sys.argv[1:]==['--resume']:work(resume=True)
    elif len(sys.argv)>1:work(tuple(map(int,sys.argv[1:])),False)
    else:work()
