"""Exact all-order reduction for the RV00 cut, keeping the simplex compact through the IBPs."""
from v20rmvglobal_reduce import a,names,one,cache,fact_all,step,paths,pos,readlayers,scorelayers,results,guard
from v20r00_chart import groups,canonical
from v20rmv import lanes
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,permutations
import json

def pent(i):
    """Removed parameter, proof rule. Flat directions use a primitive that vanishes at slot p."""
    if i in (62,63,64):return (1,2),'flat0'
    if i in (65,66,67):return (0,1,2,3),'constant7'
    if i in (68,69):return (0,1,3,4),'constant13'
    if i in (70,71):return (2,3),'flat1'
    raise ValueError(i)

def cut(N,E,j):
    K=N[:j]+N[j+1:]
    return canonical(tuple(k^K[0]for k in K),E)

@lru_cache(None)
def inventory():
    items=defaultdict(set)
    for i,((N,E),v) in enumerate(groups().items()):
        if len(N)==5:
            for j in pent(i)[0]:items[cut(N,E,j)[:2]].add(i)
        else:items[N,E].add(i)
    return {k:sorted(w)for k,w in sorted(items.items(),key=lambda p:(len(p[0][0]),p[0]))}

@lru_cache(None)
def external():
    return {g:set(e)for g,i,k,l,e,*_ in lanes()if k==l==0}

@lru_cache(None)
def needs_P(N,E):
    W=list(groups().values())
    return any(external()[g]&{7,11} for i in inventory()[N,E]for g,*_ in W[i])

def mass(fix):
    # Variables a,b parametrize the energies, c=t/(1-t).
    u,v,t=a[:3]
    assert fix in (2,3)
    x,y,m=(u,v,one)if fix==2 else (u*v,v,1+u)
    P=x+y;S=P+m;B=1+t
    D={0:0*one,1:0*one,2:0*one,3:0*one,4:0*one,8:0*one,
       5:x*t,6:y*t,7:P*t,9:x,10:y,11:P,12:m*B,13:(x+m)*B,14:(y+m)*B,15:S*B}
    return [x,y,m,P,S,t,B],D

def active(N):
    if len(N)==2:return (('plain',None),)
    if len(N)==3:return (('plain',None),('face',0))
    assert len(N)==4
    return tuple((k,j)for k in (0,1)for j in (None,0,1))

def source(N,E,side,face,fix,piv):
    energy,M=mass(fix)
    if not needs_P(N,E):del energy[3]
    m=lambda i,j:M[N[i]^N[j]]
    if len(N)==4:
        assert not m(0,1)
        j,k=2,3
        if m(0,j)==m(1,j):j,k=k,j
        A=m(0,j)-m(1,j);B=m(0,k)-m(1,k)
        assert A and all(h>0 for _,h in A.terms())and all(h>0 for _,h in B.terms())
        assert B or not (m(0,k) or m(1,k))
        if face==0 and (A==B or not m(j,k)):return
        if face==1 and not m(side,k):return
    elif len(N)==3 and face==0 and not m(1,2):return
    row=energy+[M[t]for t in E]
    h=iter(a[3:])
    V=[0*one if i==face else (one if i==piv else next(h))for i in range(min(3,len(N)))]
    if len(N)==4:
        s,u,v=V
        G=s*(m(side,j)*u+m(side,k)*v)+m(j,k)*u*v
        if not G:return
        row.extend((A,A*u+B*v))
    else:G=sum((V[i]*V[j]*m(i,j)for i,j in combinations(range(len(N)),2)),0*one)
    assert G
    row.extend([*V,sum(V),G])
    F=fact_all([w for w in row if w])
    assert all(pos(k)for k in F)
    return F,2+len(V)-int(face is not None)

@lru_cache(30000)
def planar(K,dim):
    best=(1,0,0)
    record=None
    for path in permutations(range(dim)):
        F=K
        score=(0,0,0)
        for i,j in enumerate(path):
            U=step(F,j,56)
            if U is None:break
            layers=readlayers(F,j,tuple(k+1 for k in path[i+1:]))
            score=tuple(v+w for v,w in zip(score,scorelayers(layers)))
            if score>=best:break
            F=U
        else:
            assert not F
            record=dict(path=''.join(names[k]for k in path),score=list(score))
            best=score
            if not any(best):return record
    return record

def plan(N,E,side,face):
    best=None
    piv=int(face==0)
    for fix in (3,2):
        src=source(N,E,side,face,fix,piv)
        if not src:return 'zero'
        F,d=src
        t=planar(F,d)
        if not t:continue
        w=dict(fix=fix,pivot=piv,**t)
        if best is None or w['score']<best['score']:best=w
        if not any(best['score']):return best
    if best:
        F,d=source(N,E,side,face,2,piv)
        reduced=paths(F,d,target=(0,1,0))
        assert reduced and not any(reduced['score'])and min(reduced['signs'])==1
        best['intersection']=dict(fix=2,pivot=piv,**reduced)
    return best

def solve():
    table=[];failed=[]
    for i,((N,E),src)in enumerate(inventory().items()):
        L=[]
        for side,face in active(N):
            p=plan(N,E,side,face)
            if p is None:failed.append((i,N,E,side,face))
            L.append(dict(side=side,face=face,plan=p))
        print(i,N,E,[w['plan']and ('z'if w['plan']=='zero'else w['plan']['score'])for w in L],len(cache),flush=True)
        table.append(dict(N=N,E=E,parents=src,external_P=needs_P(N,E),pieces=L))
    print('fail',failed,flush=True)
    assert not failed
    (results/'v20r00_euler_paths.json').write_text(json.dumps(table,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':
    guard(800)
    solve()
