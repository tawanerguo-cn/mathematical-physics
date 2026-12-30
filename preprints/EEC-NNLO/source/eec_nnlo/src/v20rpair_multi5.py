"""Exact primitive colours for the complete three-gluon N=5 branch.

Cancel common polynomial rows before any source expansion. The three input
rows are reconstructed as an integer identity for each E,m,sh,w and each b
power. Individual primitive directions need not be physical on their own.
"""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_color5 import stream,joint,prim,crossed,dot
from v20rpair_run5 import *
from functools import lru_cache
from contextlib import ExitStack
from itertools import combinations
from collections import Counter
from math import prod
weights=(1,80,1812,21573,164780)
axes=((1,0,0),(0,1,0),(0,0,1))
def rank(L):
    a=b=None
    for v in zip(*L):
        if not any(v):continue
        if a is None:a=v;continue
        if b is None:
            y=crossed(a,v)
            if any(y):b=y
        elif dot(b,v):return 3,None
    if a is None:return 0,None
    return (1,prim(a)) if b is None else (2,prim(b))
def active():
    pos=Counter();allR=Counter();T=Counter()
    for E,A in joint([0,1,2]):
        for p,L in A.items():
            n=sum(any(y)for y in L)
            d,q=rank(L)
            j=p[-1]
            allR[d]+=weights[j]
            T[j]+=n
            if d==1 and n>1:pos[q]+=weights[j]*(n-1)
    D=list(axes)+[q for q,k in pos.most_common() if k>=1000000]
    print('row costs',sum(T[j]*weights[j]for j in T),'rank floor',sum(x*n for n,x in allR.items()),flush=True)
    print('primitive',len(D),'savings rank one',sum(pos[q] for q in D),pos.most_common(15),flush=True)
    return D,dict(T),dict(allR)
def decompose(D):
    byplane=defaultdict(list)
    for u,v in combinations(D,2):
        a=crossed(u,v)
        if not any(a):continue
        normal=prim(a)
        i=min((k for k,t in enumerate(a)if t),key=lambda k:abs(a[k]))
        j=(i+1)%3;k=(i+2)%3
        byplane[normal].append((abs(a[i]),max(map(abs,u+v)),u,v,a[i],j,k))
    for z in byplane.values():z.sort()
    ids=set(D)
    def row(L):
        d,n=rank(L)
        if d==1 and n in ids:
            j=min((i for i in range(3)if n[i]),key=lambda i:abs(n[i]))
            return [(n,tuple(x//n[j]for x in L[j]))]
        if d==2 and all(any(x)for x in L):
            for _,__,u,v,w,j,k in byplane[n]:
                a=tuple((x*v[k]-y*v[j])for x,y in zip(L[j],L[k]))
                b=tuple((y*u[j]-x*u[k])for x,y in zip(L[j],L[k]))
                if any(t%w for t in a+b):continue
                a=tuple(t//w for t in a);b=tuple(t//w for t in b)
                if max(map(abs,a+b))>4*max(max(map(abs,f))for f in L):continue
                return [(u,a),(v,b)]
        return [(u,x)for u,x in zip(axes,L)if any(x)]
    return row
def meta():
    return results/'v20rpair_multi5.json'
def assemble():
    for c in (0,1,2):source(c);gc.collect()
    D,T,R=active()
    dec=decompose(D)
    bins=defaultdict(Counter);K=Counter();sizes=Counter();checks=0
    fname=lambda c:build/f'v20rpair_src5_{c}.txt'
    with ExitStack()as stack:
        files={d:(10+j,stack.enter_context(fname(10+j).with_suffix('.part').open('w',encoding='ascii')))for j,d in enumerate(D)}
        for E,A in joint([0,1,2]):
            for p,L in A.items():
                U=dec(L)
                for i,x in enumerate(L):
                    assert tuple(sum(d[i]*z[j]for d,z in U)for j in range(8))==x
                checks+=1
                for d,z in U:
                    assert max(map(abs,z))<2**63 and any(z)
                    c,g=files[d]
                    print(c,*p,*z,file=g)
                    bins[d][p[-1]]+=1;K[p[-1]]+=1
    rows=[]
    for i,d in enumerate(D):
        c=10+i;file=fname(c)
        file.with_suffix('.part').replace(file)
        rows.append(dict(id=c,direction=d,cost=sum(n*weights[w]for w,n in bins[d].items()),
            groups=sum(1 for z in group(c,file)),source=hashlib.sha256(file.read_bytes()).hexdigest(),counts=bins[d]))
    score=lambda counts:sum(k*weights[j]for j,k in counts.items())
    info=dict(checks=checks,weights=weights,original=T,rank_costs=R,initial=score(T),split=score(K),rows=rows)
    print('basis costs',info['initial'],info['split'],flush=True)
    print([(r['id'],r['direction'],r['groups'])for r in rows],flush=True)
    meta().write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    return info
def full():
    return json.loads(meta().read_text(encoding='utf8'))
def work(c):
    row=next(r for r in full()['rows'] if r['id']==c)
    name=build/f'v20rpair_src5_{c}.txt'
    assert hashlib.sha256(name.read_bytes()).hexdigest()==row['source']
    run(c)
def physical():
    import sympy as s
    for i in range(3):
        rows=[r for r in full()['rows']if r['direction'][i]]
        outputs=[]
        for j in range(2):
            W={k:s.S.Zero for k in range(-6,-1)}
            for r in rows:
                path=results/f"v20rpair_pole5_{r['id']}_{j}.json"
                if not path.exists():break
                for k,v in json.loads(path.read_text()).items():
                    W[int(k)]+=s.sympify(v)*r['direction'][i]
            else:
                outputs.append({k:s.expand(x)for k,x in W.items()})
        if len(outputs)!=2:continue
        for j,W in enumerate(outputs):
            path=results/f'v20rpair_pole5_{i}_{j}.json'
            if path.exists():
                old=json.loads(path.read_text())
                assert all(not s.expand(v-s.sympify(old[str(k)]))for k,v in W.items())
            else:path.write_text(json.dumps(W,default=str,indent=2)+'\n',encoding='utf8')
            print('physical',i,j,W,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='prepare':assemble()
    elif sys.argv[1]=='physical':physical()
    else:
        for c in map(int,sys.argv[1:]):work(c)
