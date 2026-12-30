"""Independent exact factorization, simplex identities and ray coverage for RV00.
The supplied paths are read as data. No integration-order search is used.
"""
import json
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from hashlib import sha256
from flint import fmpq_mpoly_ctx as Ctx
from v20r00_chart import groups,canonical
from v20rmv import lanes,results
from v20kernel import family
from v20rfguard import guard

P=Ctx.get(('x','y','t','A','B','C','D','E'))
x,y,t,*alpha=P.gens()
m=1-x-y
p=x+y
physical={3:0*x,5:x*t,9:x*(1-t),6:y*t,10:y*(1-t),12:m}
def total(edge,h):
    return sum((v for i,v in edge.items()if h&i==i),0*edge[5])
def mass(N,i,j):
    return total(physical,N[i]^N[j])
def quadratic(N):
    return sum(mass(N,i,j)*alpha[i]*alpha[j]for i,j in combinations(range(len(N)),2))

def pent(N):
    directions={
        (0,1,3,7,15):((-y,p,-x,0,0),0,0),
        (0,1,5,7,15):((-y,y,x,-x,0),-x*y*t,None),
        (0,1,5,13,15):((-y,y,0,x,-x),-x*y,None),
        (0,4,5,7,15):((0,-y,p,-x,0),0,1)}
    v,r,pivot=directions[N]
    F=quadratic(N)
    assert sum(v)==0 and F
    assert sum(F.derivative(3+i)*g for i,g in enumerate(v))==r*sum(alpha)
    if pivot is not None:assert v[pivot]==-y
    return tuple(i for i,c in enumerate(v)if c and i!=pivot)

def canon_inventory():
    data=defaultdict(set)
    ext={};ids=set();pentagons=[];mapping={};higher=[]
    for g,i,k,l,E,N,*_ in lanes():
        if k or l:continue
        assert g not in ids
        ids.add(g)
        mapping[g]=canonical(N,E)
        ext[g]=set(E)
        assert set(E)<={3,5,6,7,9,10,11,12,13,14}
        if E.count(3)>2:
            net=min(S[0]-E.count(3)for c,j,S,V,d,w in family('RV',g).terms())
            assert net>=-2
            higher.append([g,E.count(3),net])
    rows=list(groups().items())
    seen=set()
    for i,((N,E),families)in enumerate(rows):
        for g,rev,sw,l in families:
            assert g in ids and g not in seen
            assert (N,E,rev,sw)==mapping[g]
            seen.add(g)
        if len(N)!=5:
            data[N,E].add(i)
            continue
        js=pent(N)
        pentagons.append([i,list(js)])
        for j in js:
            K=[u for h,u in enumerate(N)if h!=j]
            K=tuple(u^K[0]for u in K)
            M,f,rev,sw=canonical(K,E)
            assert all(mass(M,u,v) == (
                mass(K,3-u if rev else u,3-v if rev else v).compose(
                    *((y,x)if sw&1 else (x,y)),1-t if sw&2 else t,*alpha))
                for u,v in combinations(range(4),2))
            data[M,f].add(i)
    assert seen==ids and len(ids)==965 and len(rows)==72
    useP={k:any(ext[g]&{7,11}for i in val for g,*_ in rows[i][1])for k,val in data.items()}
    return data,useP,pentagons,higher

def box(N):
    # Descent Q and the direction preserving H,Q are verified in the physical variables.
    assert not mass(N,0,1)
    j,k=2,3
    if mass(N,0,2)==mass(N,1,2):j,k=3,2
    A=mass(N,0,j)-mass(N,1,j)
    B=mass(N,0,k)-mass(N,1,k)
    assert A in (x,x*t,p*t,p)
    assert not B or B in (x,x*t,p,m+x*t,m+p*t)
    if not B:assert not mass(N,0,k)and not mass(N,1,k)
    F=quadratic(N)
    assert F.derivative(3)-F.derivative(4)==A*alpha[j]+B*alpha[k]
    v=(B-A,-B,A)
    assert sum(v)==0 and v[1]*A+v[2]*B==0
    return j,k,A,B

def branches(N):
    if len(N)==2:return {('plain',None):True}
    if len(N)==3:return {('plain',None):True,('face',0):bool(mass(N,1,2))}
    j,k,A,B=box(N)
    ans={}
    for side in (0,1):
        ans[side,None]=True
        ans[side,0]=bool(B-A)and bool(mass(N,j,k))
        ans[side,1]=bool(mass(N,side,k))
    return ans

R=Ctx.get(tuple('abcde'))
variables=R.gens()
one=R.constant(1)
registry={}
def factors(q):
    if not q:return set()
    out=set()
    for f,h in q.factor()[1]:
        t=f/f.leading_coefficient()
        s=str(t)
        registry[s]=t
        out.add(s)
    return out
def geometry(N,E,need,side,face,plan):
    j,k=2,3
    if len(N)==4:j,k,_,_=box(N)
    a,b,c,d,e=variables
    assert plan['fix']in (2,3)
    X,Y,M=(a,b,one)if plan['fix']==2 else (a*b,b,1+a)
    S=X+Y+M
    edge={3:0*a,5:X*c,9:X,6:Y*c,10:Y,12:M*(1+c)}
    D=lambda h:total(edge,h)
    T=lambda i,j:D(N[i]^N[j])
    row=[X,Y,M,S,c,1+c,*[D(h)for h in E]]
    if need:row.append(X+Y)
    # Restore the denominators of the angular and energy Jacobians.
    if plan['fix']==3:row.extend((1+a,1+b))
    n=min(3,len(N))
    keep=[i for i in range(n)if i!=face]
    assert plan['pivot']==keep[0]
    V=[0*a]*n
    for i,w in zip(keep,(one,d,e)):V[i]=w
    H=sum(V)
    row.extend(V[i]for i in keep)
    if len(N)==4:
        s,u,v=V
        G=s*(T(side,j)*u+T(side,k)*v)+T(j,k)*u*v
        A,B=T(0,j)-T(1,j),T(0,k)-T(1,k)
        row.extend((A,A*u+B*v))
    else:
        G=sum(T(i,j)*V[i]*V[j]for i,j in combinations(keep,2))
    row.extend((H,G))
    F=set()
    order=tuple('abcde'.index(q)for q in plan['path'])
    assert sorted(order)==list(range(2+len(keep)))
    for f in row:
        assert f and all(w>0 for _,w in f.terms())
        assert leading(f,order)[1]==1,(N,E,f,order)
        F.update(factors(f))
    for h in F:
        assert leading(registry[h],order)[1]==1
    return frozenset(F),order

def leading(f,axes):
    return min((tuple(int(m[k])for k in axes),c)for m,c in f.terms())

@lru_cache(5000)
def step(F,j):
    heads=[]
    out=set()
    for key in F:
        h=registry[key]
        degree=h.degrees()[j]
        if not degree:
            out.add(key);continue
        assert degree==1
        v=h.derivative(j);u=h-v*variables[j]
        out.update(factors(u));out.update(factors(v))
        for z,r in heads:out.update(factors(u*r-v*z))
        heads.append((u,v))
    assert heads
    return frozenset(out)

def verify(N,E,need,side,face,plan):
    F,order=geometry(N,E,need,side,face,plan)
    D={0:F}
    if 'masks'in plan:
        assert plan['signs']==[1]*len(order)
        masks={int(k):t for k,t in plan['masks'].items()}
        for mask,js in sorted(masks.items()):
            assert js and all(mask>>j&1 for j in js)
            D[mask]=frozenset.intersection(*(step(D[mask^(1<<j)],j)for j in js))
        assert plan['S']==2**len(order)-1 and not D[plan['S']]
    layers=[];mode='MZV';mask=0;omitted=[]
    for i,j in enumerate(order):
        W=D[mask];mask|=1<<j
        H=step(W,j)
        if 'masks'in plan:
            assert j in masks[mask]and D[mask]<=H
            if D[mask]!=H:omitted.append([i,sorted(H-D[mask])])
        else:D[mask]=H
        rows=defaultdict(set)
        for key in W:
            f=registry[key];b=f.derivative(j);d=f-variables[j]*b
            if not d or not b:continue
            e,v=leading(d,order[i+1:])
            g,w=leading(b,order[i+1:])
            u=tuple(n-m for n,m in zip(e,g))
            assert -v/w in (-1,1),(N,E,plan,key,u,-v/w)
            rows[u].add(int(-v/w))
        if any(len(z)>1 for z in rows.values()):mode='Euler'
        layers.append([[h,sorted(v)]for h,v in sorted(rows.items())])
    assert not D[mask]
    return dict(path=plan['path'],period=mode,layers=layers,dropped=omitted)

def run():
    data,useP,pentagons,higher=canon_inventory()
    filename=results/'v20r00_euler_paths.json'
    paths=json.loads(filename.read_text(encoding='utf8'))
    assert len(data)==len(paths)==66
    check=[]
    n=Counter()
    roots=Counter()
    for no,item in enumerate(paths):
        N,E=tuple(item['N']),tuple(item['E'])
        assert sorted(data.pop((N,E)))==item['parents']
        assert item['external_P']==useP[N,E]
        rem=branches(N)
        for piece in item['pieces']:
            side,face,plan=[piece[k]for k in ('side','face','plan')]
            n['pieces']+=1
            if not rem.pop((side,face)):
                assert plan=='zero'
                n['zero']+=1
                continue
            direct=verify(N,E,useP[N,E],side,face,plan)
            n['direct_'+direct['period']]+=1
            proof=direct
            if 'intersection'in plan:
                assert direct['period']=='Euler'
                proof=verify(N,E,useP[N,E],side,face,plan['intersection'])
                n['by_intersection']+=1
            assert proof['period']=='MZV'
            d=len(proof['path'])
            gamma=int(len(N)==2 or face is not None)
            assert d+gamma==5
            n['dimension_'+str(d)]+=1
            roots.update(v[0]for layer in proof['layers']for h,v in layer)
            record=dict(index=no,side=side,face=face,dimension=d,gamma_pole_bound=gamma,proof=proof)
            if proof is not direct:record['direct']=direct
            check.append(record)
        assert not rem
    assert not data
    out=dict(scope='RV00 at every integer n, b=-epsilon, after stripping z^(n+b)',
             coefficient_bound='[b^j] lies in ordinary MZV of weight <=5+j',
             rays=965,groups=72,pentagons=pentagons,reduced_geometries=len(paths),
             triple_pole_routes_and_net_powers=higher,
             counts=n,leading_sign_count=roots,paths_sha256=sha256(filename.read_bytes()).hexdigest(),entries=check)
    print(n,roots)
    (results/'v20r00_euler_check.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')

if __name__=='__main__':
    guard(800)
    run()
