"""Canonical partial fractions, double inner rapidity face of RR."""
from v20input import getlines,colors,results,Q,Poly as P
from itertools import permutations,product,combinations
from functools import cache,lru_cache
from collections import Counter,defaultdict
import sys,math,time,json,gzip
ABC=tuple(range(1,8))
vec=tuple(tuple(k>>i&1 for i in range(3)) for k in range(8))
D=(1,2,4)
def relabel(p,i):return sum(q for q,r in zip(p,vec[i])if r)
perms=tuple(tuple(j+relabel(p,i)-1 for j in (0,7,14) for i in ABC)for p in permutations(D))
def permute(t,p):return tuple(t[i]for i in p)
def canon(t):return min(permute(t,p)for p in perms)

def pattern(d,F):
    order=1 if sum(d[3:6])==0 else 3**sum(d[3:6])
    v=[0]*21
    for i,e in zip(D,d[:3]):
        v[i-1]+=e;v[i+6]+=e
    a,b=d[-2:]
    v[7]-=a;v[8]+=a-b;v[10]+=b
    for mask,exp in F:
        s=mask>>1&7
        lo=s&-s;hi=1<<(s.bit_length()-1)
        if mask&1:
            v[s-1]+=exp
            v[6+hi]+=exp
        elif mask&16:
            v[6+s]+=exp
            v[6+lo]-=exp
        else:
            v[13+(7-s if s!=7 else 7)]+=exp
            v[6+hi]+=exp;v[6+lo]-=exp
    old={tuple(v):1}
    for (i,j),power in zip(combinations(D,2),d[3:6]):
        for u in range(power):
            new=Counter()
            for t,z in old.items():
                for a,b in [(i,j),(j,i)]:
                    r=list(t);r[a-1]+=1;r[6+b]+=1;new[tuple(r)]+=z

                r=list(t);r[13+7-i-j]+=1;new[tuple(r)]-=z
            old=new
    return old
def orbit(order):
    rows=json.loads((results/f'v20backrrone_12_{order}.json').read_text(encoding='utf8'))
    tab=defaultdict(lambda:P([]))
    for c,d,f,pol in rows:
        q=P(list(map(Q,pol)))
        for t,z in pattern(d,f).items():
            assert sum(t[:7])==sum(t[7:14]) and sum(t[:7])+sum(t[14:])==-order
            if z:tab[c,canon(t)]+=z*q
    return {k:q for k,q in tab.items()if q}

@cache
def circuits():
    from flint import fmpq_mat
    priority=(1,2,4,7,3,5,6)
    out=[]
    for size in (3,4):
        for row in combinations(priority,size):
            m=fmpq_mat([list(vec[i])for i in (*row[1:],row[0])]).transpose()
            a,q=m.rref()
            if q!=size-1 or not all(a[i,size-1]for i in range(q)):continue
            out.append((row[0],tuple((j,a[i,size-1])for i,j in enumerate(row[1:]))))
    return out
@cache
def relation(Den):
    # Use the first linear dependence in the chosen ordering.
    from flint import fmpq_mat
    for a,ops in circuits():
        if all(j in Den for j,k in ops):return a,ops,None
    ids=[]
    for d in (*Den,*D):
        if d in ids:continue
        A=fmpq_mat([list(vec[j]) for j in (*ids,d)])
        if A.rank()<len(ids)+1:
            if d in Den:
                raise AssertionError(Den)
        else:ids.append(d)
    assert len(ids)==3
    m=fmpq_mat([list(vec[i])for i in ids]).inv()
    basis={i:tuple((k,m[j,u])for u,k in enumerate(ids)if m[j,u])for j,i in enumerate(D)}
    return None,None,basis
def touch(t,j,n):
    a=list(t);a[j-1]+=n;return tuple(a)
@cache
def reduce(t):
    den=tuple(i for i in ABC if t[i-1]<0)
    lead,ops,base=relation(den)
    if lead is None:
        for i in ABC:
            if t[i-1]>0 and (i not in D or base[i]!=((i,Q(1)),)):
                lead=i
                ops=base[i]if i in D else tuple((j,Q(1))for j in D if i&j)
                break

    if lead is None:return ((t,Q(1)),)
    out=defaultdict(Q)
    for j,c in ops:
        for h,q in reduce(touch(touch(t,lead,-1),j,1)):out[h]+=c*q
    return tuple((h,q)for h,q in out.items()if q)
def reduce_all(src):
    out=defaultdict(lambda:P([]))
    scaled=defaultdict(lambda:P([]))
    for (c,t),w in src.items():
        for p in perms:
            h=permute(t,p);scaled[c,h]+=w
    print('expanded',len(scaled),flush=True)
    for (c,h),w in scaled.items():
        X,Y,Z=reduce(h[:7]),reduce(h[7:14]),reduce(h[14:])
        for (a,x),(r,y),(v,z)in product(X,Y,Z):
            out[c,a+r+v]+=w*(x*y*z)
    return {k:v/6 for k,v in out.items()if v}
def dump(k):
    start=time.monotonic()
    d=orbit(k);print('orbits',len(d),Counter(c for c,t in d),flush=True)
    d=reduce_all(d)
    print('reduced',len(d),Counter(c for c,t in d),round(time.monotonic()-start,2),flush=True)
    with gzip.open(results/f'v20backgap12_pre_{k}.gz','wt',encoding='utf8')as f:
        for (c,t),w in sorted(d.items()):f.write(json.dumps((c,t,list(map(str,w.coeffs()))))+'\n')
    return d
def load(k):
    with gzip.open(results/f'v20backgap12_pre_{k}.gz','rt',encoding='utf8')as f:
        return {(c,tuple(t)):P(list(map(Q,w)))for c,t,w in map(json.loads,f)}
def connected(t):
    active=tuple((i%7+1) for i,w in enumerate(t)if w<0 and (i>=14 or i%7+1 not in D))
    if 7 in active:return True
    return len(set([j for j in active if j in (3,5,6)]+[7-j for j in active if j in D]))>1
def reflected(k):
    raw=load(k)
    out=defaultdict(lambda:P([]))
    for (c,t),w in raw.items():
        if not connected(t):continue
        out[c,t]+=w/2;out[c,t[7:14]+t[:7]+t[14:]]+=w/2
    return {key:v for key,v in out.items()if v}
if __name__=='__main__':
    for k in (3,2):dump(k)
