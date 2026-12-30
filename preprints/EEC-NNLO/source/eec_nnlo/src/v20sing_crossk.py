"""Scaling-energy partial fractions and k connection for cross-line G_P."""
from v20sing_cross import *
from v20sing_gk import setup
from v20four_k import unpack,parse,dlog

def refl(f):
    vs=list(ring.gens());vs[0]=1-vs[0]
    return Rat(f.num.compose(*vs),f.den.compose(*vs)).reduce()
def conn(key):
    ls,c,w=key
    for j,i in enumerate(ls):yield (ls[:j]+ls[j+1:],c,w),LF[i],1
    for u,d,c0 in diffs(w,vl):yield (ls,c,u),d,c0
    if c==1:yield (tuple(sorted(ls+(2,))),0,w),lam,-1

def scale():
    def endpoint(f):
        return at0(refl(f),True) if f else Rat(0)
    L0=[endpoint(f)for f in LF]
    V0=[endpoint(f)for f in vl]
    vletters=[];vmap={}
    for f in V0:
        v=description(f)
        if v not in vletters:vletters.append(v)
        vmap[description(f)]=vletters.index(v)
    vref=[vmap[description(f)] for f in V0]
    print('L0',list(map(description,L0)),'V0',vletters,flush=True)
    roots={}
    def reg(a):
        u=description(a)
        if u not in roots:roots[u]=a.reduce()
        return u
    reg(Rat(0));reg(Rat(1))
    @lru_cache(None)
    def push(d):
        # parse only rational functions represented by their assigned index
        r=refl(seen[d])
        out=[]
        for V,s in [(r.num,1),(r.den,-1)]:
            for f,n in linear(V):
                if degree(f)>0:out.append((reg(root_t(f)),int(n)*s))
        return out
    seen={}
    @lru_cache(None)
    def expand(key):
        ls,c,w=key
        bkey=(tuple(sorted(description(L0[i])for i in ls)),int(bool(c)),tuple(vref[j] for j in w))
        if w and w[0]==11:
            assert len(w)==1
            return expand((tuple(sorted(ls+(2,))),c,()))
        out=Counter()
        if '1' not in bkey[0]:out[bkey,()]+=1
        for sub,d,c in conn(key):
            k=description(d);seen[k]=d
            for h,s in push(k):
                for (s0,L),w in expand(sub).items():out[s0,(h,)+L]+=s*c*w
        return {k:v for k,v in out.items()if v}
    P=defaultdict(dict)
    start=time.monotonic()
    for j,((ls,c,w),p,q0) in enumerate(load('cross_angular')):
        state=tuple(ls),c,tuple(w)
        w=refl(unpack(p,q0))
        terms=expand(state)
        for pole,n,coef in split(w):
            h=None if pole is None else reg(pole)
            for (s,word),v in terms.items():add(P[h,n],(s,word),coef*v)
        if j%60==0:print(j,sum(map(len,P.values())),time.monotonic()-start,flush=True)
    print('s poles',list(P),'alphabet',list(roots),'n',sum(map(len,P.values())),flush=True)
    I=primitive(roots)
    R={}
    for (p,n),terms in P.items():
        for (state,L),u in terms.items():
            if not u:continue
            for w,c in I(p,n,L).items():add(R,(*state,w),(u*c).reduce())
        print('primitive',p,n,len(R),time.monotonic()-start,flush=True)
    return reduce(R),vletters

def finish(T):
    col={}
    for (ls,c,w,v),p,d in T['terms']:
        add(col,(tuple(ls),c,tuple(w),tuple(v)),unpack(p,d))
    col=reduce(col)
    nums=[];stack=[];slots={}
    def idx(k):
        if k not in slots:
            slots[k]=len(stack);stack.append(k)
        return slots[k]
    for key,u in col.items():nums.append([idx(key),*write_term(u)])
    V=list(map(parse,T['vletters']))
    U={h:parse(h) for L,c,w,v in col for h in v}
    rows=[];names=set()
    @lru_cache(None)
    def worddiff(w,i):
        return tuple((u,description(d),s)for u,d,s in diffs(w,U if i else V))
    for L,c,w,v in stack:
        row=Counter()
        def rec(k,a,r):
            for p,m in dlog(a).items():row[idx(k),p]+=r*m
        for j,s in enumerate(L):rec((L[:j]+L[j+1:],c,w,v),s,1)
        for word,d,s in worddiff(w,0):rec((L,c,word,v),d,s)
        for word,d,s in worddiff(v,1):rec((L,c,w,word),d,s)
        rows.append([[v,p,c]for (v,p),c in row.items()if c])
        names.update(p for v,p,c in rows[-1])
    wt=lambda u:len(u[0])+2*u[1]+len(u[2])+len(u[3])
    for i,row in enumerate(rows):
        for j,p,c in row:assert wt(stack[i])==wt(stack[j])+1
    d=dict(scope='G_P cross-line, four pairs counted, Born, a^3*kappa stripped',
           labeling='state=(log arguments, power of zeta2, angular word, scaling-energy word)',
           states=stack,matrix=rows,weights=[nums],connection_polys=sorted(names),
           vletters=T['vletters'])
    powers,e=setup(d)
    d['powers']=dict(powers);d['excess']=e
    d['stats']=dict(states=len(stack),links=sum(map(len,rows)),coefficients=len(nums),
             max_weight=max(map(wt,stack)))
    return d
if __name__=='__main__':
    import sys
    if '--resume' not in sys.argv:
        f,V=scale()
        print('projected',len(f),flush=True)
        save('cross_t',dict(terms=[[state,*write_term(r)]for state,r in f.items()],vletters=V))
    d=finish(load('cross_t'))
    print(d['stats'],d['vletters'],d['powers'],d['excess'],flush=True)
    save('cross_g',d)


