"""Massless vector current, bare q qbar Q Qbar loop-tree interference in CDR.
Run from the project root with python src/v4q_kernel.py. See derivations/v4q.md.
"""
from collections import Counter, defaultdict, namedtuple
from functools import lru_cache
from itertools import combinations, product
import gzip
import json
from pathlib import Path
from flint import fmpq, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT/'results/v4q_kernel.json.gz'
VARS = ('D','s12','s13','s14','s23','s24','s34','l2','l1','l2p','l3','l4')
R = fmpq_mpoly_ctx.get(VARS)
D, *s = R.gens()
zero, one = R.constant(0), R.constant(1)
E = tuple(tuple(int(i==j) for j in range(5)) for i in range(5))
p1,p2,p3,p4,L = E
edges = list(combinations(range(4),2))
H,G,U,A,B,C,T = range(-1,-8,-1)
def add(*args):
    return tuple(map(sum,zip(*args)))
def neg(p):
    return tuple(-j for j in p)
def sub(p,q):
    return add(p,neg(q))
K = add(p3,p4)
PH = neg(add(*E[:4]))

@lru_cache(None)
def dot(p,q):
    """Minkowski scalar product, massless external lines, no Gram identities."""
    a = sum((p[i]*q[j]+q[i]*p[j])*s[k] for k,(i,j) in enumerate(edges))
    b = sum((p[i]*q[4]+q[i]*p[4])*s[i+7] for i in range(4))
    return (a+b)*fmpq(1,2)+p[4]*q[4]*s[6]

def mask(p):
    if -1 in p: p = neg(p)
    assert p[-1]==0 and set(p)<={0,1} and sum(p)>=2, p
    return sum(j<<i for i,j in enumerate(p))

def chain(start,end,seq):
    """Ordered vertices from quark to antiquark. Each vertex emits its momentum."""
    cur = start
    word,den = [],[]
    for i,(mu,k) in enumerate(seq):
        if i:
            word.append(cur)
            den.append(cur)
        word.append(mu)
        cur = add(cur,k)
    assert cur==neg(end),(seq,cur,end)
    return tuple(word),tuple(den)

def route(den):
    """Find l_old = sign*l_new + t with all routed propagators positive masks."""
    old = [p[:4]+(0,) if p[-1]==1 else tuple(-x for x in p[:4])+(0,) for p in den if p[-1]]
    for sign,skip in product([1,-1],old):
        new = [sub(p,skip) if sign==1 else sub(skip,p) for p in old]
        if all(set(p)<={0,1} for p in new):
            masks=tuple(sorted(sum(j<<i for i,j in enumerate(p)) for p in new))
            assert len(set(masks))==len(masks) and all(a&b==a for a,b in zip(masks,masks[1:]))
            def shift(p):
                if isinstance(p,int) or not p[-1]:return p
                return tuple(p[i]-p[-1]*skip[i] for i in range(4))+(sign*p[-1],)
            return shift,masks,shift(L)
    raise ValueError(den)

Diagram = namedtuple('Diagram','name col primary secondary ext loop factor routing')
def tree(order,side):
    x,y,z,w = (E[i] for i in order)
    k = add(z,w)
    seq = [(T,k),(H,PH)][::side]
    primary,ds = chain(x,y,seq)
    return primary,(T,),tuple(map(mask,ds+(k,)))

def diagrams():
    def make(name,col,u,v,ds,expand=None):
        a,d = chain(p1,p2,u)
        b,e = chain(p3,p4,v)
        den = d+e+tuple(ds)
        shift,masks,routing = route(den)
        ext = tuple(sorted(mask(p) for p in den if not p[-1]))
        assert len(masks)+len(ext)==5
        if expand is None: expand=[({},1,None)]
        for rep,n,pair in expand:
            def word(w):return tuple(shift(rep.get(x,x)) for x in w)
            f = one*n if pair is None else n*dot(*map(shift,pair))
            yield Diagram(name,col,word(a),word(b),ext,masks,f,routing)
    def triple(k):
        # A and B emitted by the split line. All three V momenta outgoing.
        x,y,z = neg(L),sub(L,k),k
        return [({B:A,C:sub(x,y)},1,None),({C:B,A:sub(y,z)},1,None),
                ({A:C,B:sub(z,x)},1,None)]
    def split(k):
        return [(A,L),(B,sub(k,L))]
    for side in (1,-1):
        a = [(G,K),(H,PH)][::side]
        b = [(G,neg(K))]
        lab = 'R' if side==-1 else 'L'
        # Self energy and exchange across a proper arc of an open fermion line.
        for i,j in [(0,1),(0,2),(1,1),(1,2)]:
            u = a[:i]+[(U,L)]+a[i:j]+[(U,neg(L))]+a[j:]
            col = 'F-A/2' if any(mu==G for mu,_ in a[i:j]) else 'F'
            yield from make('primary'+lab+str(i)+str(j),col,u,b,[L,K])
        v = [(U,L)]+b+[(U,neg(L))]
        yield from make('secondary'+lab,'F-A/2',a,v,[L,K])
        u = [(C,K),(H,PH)][::side]
        yield from make('tripleQ'+lab,'A/2',u,split(neg(K)),[K,L,add(K,L)],triple(neg(K)))
        # Vacuum polarizations, ghost orientations averaged under L <-> K-L.
        t = sub(K,L)
        x,y,z = sub(L,t),add(t,K),neg(add(K,L))
        def tensor(v,w,n):
            return ({A:v,B:w},n,None)
        def metric(v,w,n):
            return ({B:A},n,(v,w))
        # 1/2 [(D-2)XX+g(YY+ZZ)+YZ+ZY] and symmetrized ghost.
        glue = [tensor(x,x,(D-2)*fmpq(1,2)),metric(y,y,fmpq(1,2)),metric(z,z,fmpq(1,2)),
                tensor(y,z,fmpq(1,2)),tensor(z,y,fmpq(1,2))]
        ghost = [tensor(L,t,fmpq(1,2)),tensor(t,L,fmpq(1,2))]
        quark = [tensor(L,t,4),tensor(t,L,4),metric(L,t,-4)]
        for name,col,terms in [('glue','A',glue),('ghost','A',ghost),('quark','f',quark)]:
            yield from make(name+lab,col,[(A,K),(H,PH)][::side],[(B,neg(K))],[K,K,L,t],terms)
    for j in range(3):
        ab=split(K)
        u=ab[:j]+[(H,PH)]+ab[j:]
        yield from make('tripleq'+str(j),'A/2',u,[(C,neg(K))],[K,L,sub(K,L)],triple(K))
        for name,order in [('parallel',1),('reverse',-1)]:
            v = [(mu,neg(k)) for mu,k in ab][::order]
            yield from make(name+str(j),name,u,v,[L,sub(K,L)])

@lru_cache(2048)
def wick(w):
    if not w:return [((),1)]
    return [(((w[0],x),)+rest,(-1)**(j-1)*sgn)
            for j,x in enumerate(w[1:],1) for rest,sgn in wick(w[1:j]+w[j+1:])]

@lru_cache(1024)
def pattern(words):
    """Trace(s) divided by tr(1) each, as D^d times products of scalar products."""
    arcs=[]
    for i,w in enumerate(words):
        for j,k in enumerate(w):
            if k<0 and w.count(k)==2:
                t=w[j:]+w[:j]
                arcs.append((t.index(k,1),i,t))
    tab=Counter()
    if arcs:
        j,i,t=min(arcs)
        u,v=t[1:j],t[j+1:]
        def term(z,c,power):
            w=words[:i]+(z,)+words[i+1:]
            for d,p,n in pattern(w):tab[d+power,p]+=n*c
        term(u+v,(-1)**len(u),1)
        for l,x in enumerate(u):term(u[:l]+u[l+1:]+(x,)+v,2*(-1)**l,0)
    else:
        for match in product(*(wick(w) for w in words)):
            d=0; n=1; pairs=[]
            for edges0,sgn in match:
                n*=sgn
                pairs.extend(edges0)
            while any(min(x,y)<0 for x,y in pairs):
                i=next(i for i,e in enumerate(pairs) if min(e)<0)
                x,y=sorted(pairs.pop(i))
                if x==y:
                    d+=1
                    continue
                j=next(j for j,e in enumerate(pairs) if x in e)
                t,u=pairs.pop(j)
                pairs.append((y,t if u==x else u))
            tab[d,tuple(sorted(tuple(sorted(e)) for e in pairs))]+=n
    return [(d,p,n) for (d,p),n in tab.items() if n]

ORDERS={'D':(0,1,2,3),'X':(0,3,2,1),'Y':(2,1,0,3),'S':(2,3,0,1)}
def traces(diag,kind,side):
    a,b,ds=tree(ORDERS[kind],side)
    if kind in ('Y','S'):a,b=b,a
    u=(p1,)+diag.primary+(p2,)
    v=(p3,)+diag.secondary+(p4,)
    if kind in ('D','S'):words=(u+a[::-1],v+b[::-1])
    else:words=(u+b[::-1]+v+a[::-1],)
    return words,tuple(sorted(diag.ext+ds))

def spin(words):
    slashes = []
    def token(x):
        if isinstance(x,int):return x
        slashes.append(x)
        return len(slashes)-1
    key = tuple(tuple(map(token,w)) for w in words)
    total = zero
    for degree,pairs,c in pattern(key):
        f=one*c
        for i,j in pairs:
            f=f*dot(slashes[i],slashes[j])
            if not f:break
        if f:total=total+f*(D**degree)
    return -4**len(words)*total

def weights(col,kind):
    """Fierz color sums / N_c, inclusive flavor relabeling, identical sign."""
    if kind=='S':return {'S':fmpq(1,16)} if col in ('parallel','reverse') else {}
    if kind=='D':
        return {'F':{'FFf':1},'A':{'FAf':1},'A/2':{'FAf':fmpq(1,2)},'f':{'Fff':1},
                'F-A/2':{'FFf':1,'FAf':fmpq(-1,2)},
                'parallel':{'FFf':2,'FAf':-1},
                'reverse':{'FFf':2,'FAf':fmpq(-1,2)}}[col]
    # -F(F-A/2) * coefficient
    return {'F':{'FFF':-1,'FFA':fmpq(1,2)},'A':{'FFA':-1,'FAA':fmpq(1,2)},
            'A/2':{'FFA':fmpq(-1,2),'FAA':fmpq(1,4)},
            'f':{'FFf':-1,'FAf':fmpq(1,2)},
            'F-A/2':{'FFF':-1,'FFA':1,'FAA':fmpq(-1,4)},
            'parallel':{'FFF':-1,'FFA':fmpq(3,2),'FAA':fmpq(-1,2)},
            'reverse':{'FFF':-1,'FFA':1,'FAA':fmpq(-1,4)}}[col]

def reduced(only=None):
    out=defaultdict(lambda:zero)
    routes={}
    for g in diagrams():
        if only and g.name not in only:continue
        routes[g.name]=g.routing
        for k,side in product(ORDERS,(1,-1)):
            if not weights(g.col,k):continue
            words,den=traces(g,k,side)
            key=(g.name,k,side,g.col,den,g.loop)
            out[key]=out[key]+spin(words)*g.factor
    return out,routes

def terms(f):
    return [[int(c.p),int(c.q),*map(int,e)] for e,c in f.terms()]

def save(path=TARGET,only=None):
    out,routes=reduced(only)
    table=defaultdict(lambda:zero)
    labels=defaultdict(list)
    for (name,k,side,col,external,loop),f in out.items():
        for color,w in weights(col,k).items():
            key=(color,external,loop)
            table[key]=table[key]+f*w*fmpq(1,16)
            labels[key].append((name,k,side))
    keys=[key for key in sorted(table) if table[key]]
    obj=dict(variables=VARS,rows=[[*key,terms(table[key])] for key in keys],
             labels=[labels[key] for key in keys],routing=routes)
    print(len(routes),'diagrams',len(out),'interferences',len(keys),'rows',sum(len(i[3]) for i in obj['rows']),'terms',flush=True)
    with path.open('wb') as file, gzip.GzipFile(fileobj=file,mode='wb',mtime=0,compresslevel=7) as fp:
        fp.write(json.dumps(obj,separators=(',',':')).encode())
if __name__=='__main__':
    save()
