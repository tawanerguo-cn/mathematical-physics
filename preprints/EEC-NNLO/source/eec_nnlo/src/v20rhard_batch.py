"""Canonical relabeling and colour batching of the full n=0 connected RR input."""
from v20rhard_run import *
from v20rhard_scan import cacheclear
from itertools import permutations
import gzip,sys,os
from hashlib import sha256
PERMS=tuple(a+b for a in permutations(range(2))for b in permutations(range(2,5)))
def permute(e,p):
    return tuple(sorted(sum(1<<p[i]for i in range(5)if k>>i&1)for k in e))
@lru_cache(None)
def positions(p):
    return tuple(EDGES.index(tuple(sorted((p.index(i),p.index(j)))))for i,j in EDGES)
@lru_cache(None)
def reduced(e):
    return min((compressed(permute(e,p)),p)for p in PERMS)
@lru_cache(None)
def orbits():
    T,K=plans();T0=defaultdict(list)
    for i,r in T.items():
        e=tuple(r['masks'])
        if 3 not in e:T0[reduced(e)[0]].append(int(i))
    out={}
    for o,h in T0.items():
        assert len({T[str(i)]['kind']for i in h})==1
        t=T[str(h[0])];e=tuple(t['masks'])
        if t['kind']=='MZV':
            qs=[(T[str(i)]['cost'],i)for i in h]
            cost,k=min(qs)
            r=T[str(k)];gauge=r['gauge']
            modes=[dict(P=None,order=tuple(r['order']),cost=r['cost'])]
        else:
            k=h[0];z=K[str(k)]['fold'];gauge=4
            modes=[dict(P=tuple(r['knots']),order=tuple(r['order']),cost=r['cost'])for r in z]
            cost=sum(t['cost']for t in modes)
        H=compressed(T[str(k)]['masks'])
        members={}
        for i in h:
            L=T[str(i)]['masks']
            e1,p=min((permute(L,p),p)for p in PERMS if compressed(permute(L,p))==H)
            members[i]=(e1,p)
        out[min(h)]=dict(gauge=gauge,cost=cost,members=members,modes=modes,seed=k)
    return out
def prepare(ids):
    OR=orbits();which={j:key for key in ids for j in OR[key]['members']}
    raws=defaultdict(lambda:defaultdict(list));info=defaultdict(list)
    for i,e,L in data(which):
        key=which[i];e1,p=OR[key]['members'][i];idx=positions(p)
        cs=Counter(q[0]for q in L);nc=Counter()
        assert e1==permute(e,p)
        for c,j,m,a,b in L:
            if m[0]!='0':continue
            nc[c]+=1
            raws[key][e1,c].append((c,j,''.join(m[k]for k in idx),a,b))
        info[key].append(dict(i=i,e=e,p=p,count=dict(cs),used=dict(nc)))
    return raws,info
def rawcol(L):
    return sorted(set(k[1]for k in L))
def source(key,L):
    o=orbits()[key]
    return {h:numerator(h[0],v,0,o['gauge'])for h,v in L.items()}
def normalized(O,e,T):
    """At n=0 strip common masses and restore the homogeneous H powers."""
    _,pairs,shared=group(e)
    if not shared:return O.expression(T)
    G=defaultdict(dict)
    index=tuple(sorted(set(e)))
    for ((a,c,d),v),w in T.items():
        if any(v[-len(shared):]):continue
        j=2*(d-1)-(len(e)+4-a-c)-sum(v[t+2]for t,i in enumerate(index)if i in pairs)
        assert j>=0
        G[j][(a,c,d),v]=w
    H=O.F['factors'][3 if O.fused else 4]if isinstance(O,Folded)else O.forms[-1]
    all0=[];maxp=0
    for j,Y in G.items():
        V,p=O.expression(Y);maxp=max(maxp,p)
        factor,r=O.K.product([(H,j)])
        assert factor==1
        all0.append((V,p,r))
    out=defaultdict(Poly)
    for V,p,r in all0:
        for k,y in V.items():out[plus(k,r)]+=y.left_shift(maxp-p)
    return {k:y for k,y in out.items()if y},maxp
def precompute(key,T,branch=0,normalize=False,shifted=False):
    ctx.cap=max(ctx.cap,16)
    o=orbits()[key];gauge=o['gauge']
    u=o['modes'][branch];P=u['P']
    tables=[];maxpole=0;D=None
    objects={}
    for (e,c),V in T.items():
        if e not in objects:objects[e]=Folded(e,P,gauge,shifted)if P else Ordinary(e,gauge)
        O=objects[e]
        if D is not None:assert O.D==D
        D=O.D;E,j=normalized(O,e,V)if normalize else O.expression(V)
        if E:tables.append((c,E,j));maxpole=max(maxpole,j)
    out=defaultdict(lambda:defaultdict(Poly))
    for c,E,j in tables:
        for k,w in E.items():out[c][k]+=w.left_shift(maxpole-j)if maxpole!=j else w
    out={c:{k:v for k,v in E.items()if v}for c,E in out.items()if E}
    return D,out,maxpole,u['order'],bool(P and O.fused)
def quotient(d):
    """Find an independent colour basis over Q and exact dependencies."""
    U=[];pivot0=[];basis0=[];expressions={};q={}
    for c,E in sorted(d.items(),key=lambda y:len(y[1])):
        S=dict(E);combination={}
        for pc,a,m in pivot0:
            if a not in S or not S[a][m]:continue
            z=S[a][m]/q[pc][a][m]
            combination[pc]=z
            for k,v in q[pc].items():
                t=S.get(k,0)-z*v
                if t:S[k]=t
                else:S.pop(k,None)
        if S:
            a=min(S);m=next(i for i in range(len(S[a]))if S[a][i])
            pivot0.append((c,a,m));q[c]=S
            combination[c]=Q(1)
        expressions[c]=combination
    return q,expressions
def estimates():
    T=orbits();print('orbits',len(T),Counter(r['cost']for r in T.values()),'branches',sum(len(t['modes'])for t in T.values()))
    print(sorted((v['cost'],k,len(v['members']))for k,v in T.items()),flush=True)
if __name__=='__main__':estimates()
