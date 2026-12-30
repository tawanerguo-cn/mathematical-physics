"""Independent resultant replay for the uniform RR four-particle period certificate."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
from hashlib import sha256
import json
import sys
from flint import fmpq_mpoly_ctx as Ctx
from v20wglobal_tail import archive,stored,base,chart,charts,fraction,central,cross,combine,source,shape,results
from v20rfglobal_tree import relevant,load,support
from v20rfguard import guard

S=Ctx.get(tuple('j'+str(i)for i in range(7)))
var=S.gens()
registry={}
def decompose(f):
    if not f:return set()
    out=set()
    for q,e in f.factor()[1]:
        q=q/q.leading_coefficient()
        registry[str(q)]=q
        out.add(str(q))
    return out

def leading(f,axes):
    return min((tuple(int(m[abs(k)-1])*(1 if k>0 else -1)for k in axes),c)for m,c in f.terms())
def start(K,V,g,seq):
    ans=set(map(str,var[:len(V)]))
    for j in range(len(V)):registry[str(var[j])]=var[j]
    for k in K:
        u=[]
        for e,c in k:
            assert c>0 and all(not n or j in V or j==g for j,n in enumerate(e))
            u.append((tuple(e[h]for h in V)+(0,)*(7-len(V)),c))
        assert len(dict(u))==len(u)
        q=S.from_dict(dict(u))
        assert leading(q,seq)[1]==1,(V,seq,q,leading(q,seq))
        ans.update(decompose(q))
    return frozenset(ans)
@lru_cache(10000)
def forward(K,j):
    F=set()
    roots=[]
    for t in sorted(K):
        q=registry[t]
        d=q.degrees()[j]
        if not d:F.add(t);continue
        assert d==1
        b=q.derivative(j);a=q-var[j]*b
        F.update(decompose(a));F.update(decompose(b))
        for u,v in roots:F.update(decompose(a*v-u*b))
        roots.append((a,b))
    assert roots
    return frozenset(F)

def replay(K,V,g,q):
    axes=tuple(q['slots'])
    gauge=q['gauge']
    assert gauge in g if g else gauge is None
    assert sorted(axes)==sorted(i for i in V if i!=gauge)
    d=len(axes)
    assert sorted(q['path'])==sorted('abcdefg'[:d])
    seq=[('abcdefg'.index(m)+1)*sign for m,sign in zip(q['path'],q.get('signs',[1]*d))]
    assert sorted(map(abs,seq))==list(range(1,d+1))
    D={0:start(K,axes,gauge,seq)}
    if 'masks'in q:
        masks={int(k):a for k,a in q['masks'].items()}
        assert q['S']==(1<<d)-1
        for B,v in sorted(masks.items()):
            assert v and all(B>>j&1 for j in v)
            D[B]=frozenset.intersection(*(forward(D[B^(1<<j)],j)for j in v))
    B=0;trace=[]
    for i,t in enumerate(seq):
        j=abs(t)-1;W=D[B]
        H=forward(W,j)
        B|=1<<j
        if 'masks'in q:
            assert j in masks[B]and D[B]<=H
        else:D[B]=H
        R=defaultdict(set)
        for h in W:
            f=registry[h]
            A=f.derivative(j);b=f-A*var[j]
            if not A or not b:continue
            U,p=leading(b,seq[i+1:]);T,r=leading(A,seq[i+1:])
            assert -p/r in (1,-1)
            R[tuple(e-h for e,h in zip(U,T))].add(int(-p/r))
        assert all(len(v)==1 for v in R.values()),(q,R)
        trace.append([len(W),len(H)-len(D[B]),sorted((h,next(iter(v)))for h,v in R.items())])
    assert not D[B]
    return trace

def inputs(key,old,p):
    if p.get('original'):
        name,K,V,G=base(key,old)
        axes=old['axes']
        yield K,V,G,dict(slots=axes,gauge=old.get('gauge'),path='abcdefg'[:len(axes)])
    elif not p.get('method'):
        name,K,V,G=chart(key,p['chart'])
        yield K,V,G,p
    elif p['method']=='omitZ':
        assert key[0]in (0,1)
        K,V=cross(key)
        yield K,V,(),p
    else:
        if p['method']=='fraction':Y=[fraction(key)]
        elif p['method']=='central':Y=[central(key)]
        else:
            assert shape(key[1])==p['method']
            Y=charts(key)
        assert len(Y)==len(p['parts'])
        for (K,V,G),u in zip(Y,p['parts']):
            if 'sum'in p:
                i,j=p['sum']
                assert i in G and j in G and i!=j
                K=combine(K,i,j);G=tuple(k for k in G if k!=j)
            yield K,V,G,u

def run(full=False):
    T=load();items=list(archive());q=stored()
    assert len(relevant())==192 and len(items)==len(q)==206 and set(q)=={t for t,_,_ in items}
    assert [key for tag,key,P in items if tag.startswith('g')and tag.endswith('_0')]==relevant()
    assert [key for tag,key,P in items if tag.startswith('m')]==[(i,j)for i in (0,1,2)for j in range(3 if i<2 else 5)]
    if full:
        raw,physical=support()
        assert dict(physical)=={tuple(map(tuple,row[:3])):row[3]for row in T['physical']}
        assert dict(raw)=={tuple(map(tuple,row[:3])):row[3]for row in T['support']}
    traces={}
    n=Counter();tally=Counter();L=Counter();nr=0
    for tag,key,P in items:
        p=q[tag];traces[tag]=[]
        method=p.get('method','original'if p.get('original')else'intersect')
        n[method]+=1
        for K,V,G,u in inputs(key,P,p):
            try:
                r=replay(K,V,G,u)
            except Exception:
                print('failed',tag,key,u,flush=True)
                raise
            assert len(r)==len(P['axes'])
            tally[len(r)]+=1
            nr+=any(m for _,m,layer in r)
            L.update(v for _,_,layer in r for h,v in layer)
            traces[tag].append(r)
    print(n,tally,L,nr,len(registry))
    files=['v20rfglobal_paths','v20rfglobal_mixed','v20rfglobal_masks','v20wglobal_plans']
    out=dict(supports=192,archived_plans=195,mixed=11,methods=n,dimension=tally,levels=L,
             strict_intersections=nr,traces=traces,source_count=sum(r[3]for r in T['physical']),
             digest={f:sha256((results/(f+'.json')).read_bytes()).hexdigest()for f in files})
    (results/'v20wglobal_check.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')

if __name__=='__main__':
    guard(850)
    run('--full'in sys.argv)
