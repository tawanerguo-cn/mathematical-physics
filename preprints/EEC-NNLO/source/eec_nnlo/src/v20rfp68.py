"""Two reflected pairs of pinched boxes for RV00 group 68."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
import gc,json,gzip,sys,os
from collections import defaultdict
from flint import ctx
import v20rmv_pinch as p
from v20rmv_hard import (groups,results,dest,best,Q,Poly,status,store,restore,cacheclear,colors,s)
from v20rayaudit import audit
ctx.cap=16
ctx.threads=1

N,E=list(groups())[68]
assert N==(0,1,5,13,15) and not E
ids=[r[0]for r in groups()[N,E]]
origin=dest/'raw68.gz'
final=results/'v20rmv_00_68_0.json'
swap=(1,0,2,4,3,5,7,6,12,11,10,9,8,13)
plans={0:best(p.mask(N,0),E),1:(576,(2,3,4,4,3,2),10,(3,1,4,5,2,0))}
jobs=((1,-2),(6,-1),(0,-1),(1,-1),(6,0),(2,0),(0,0),(1,0))


def save(f,d):
    t=f.with_suffix('.part')
    t.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    t.replace(f)


def read(f):return json.loads(f.read_text(encoding='utf8'))


def raw(c,n):
    if not origin.exists():p.cached(N,E,68)
    mixing={2:Q(1),1:Q(1,2),0:Q(1,4)}if c==2 else {c:Q(1)}
    T=defaultdict(Poly)
    with gzip.open(origin,'rt',encoding='utf8')as fp:
        for line in fp:
            if int(line[1])not in mixing:continue
            j,P,V,u,f=json.loads(line)
            if P[0]<=n:T[c,tuple(P),tuple(V),u]+=Poly([Q(t)*mixing[j]for t in f])
    return {k:v for k,v in T.items()if v}


def flip(U):
    lo,v=U
    return tuple(lo[j]for j in swap[:-1]),v.compose(*(p.G[i]for i in swap))


def paired(D,i,only_other=False):
    W=defaultdict(list)
    for (j,a),z in D.items():
        if j==i and not only_other:W[i,a].append(z)
        if j==4-i:W[i,a].append(flip(z))
    return {k:y for k,V in W.items()if(y:=p.normalize(V))[1]}


def tile(c,n,i):return dest/f'68_pair_{c}_{n}_{i}.gz'
def checkpt(c,n,i):return dest/f'68_pair_{c}_{n}_{i}.json'


def make(c,n,js,check=False):
    from v20rfpent65_pack import compact
    todo=[j for j in js if check or not(tile(c,n,j).exists()or checkpt(c,n,j).exists())]
    if not todo:return
    T=raw(c,n)
    status('start',c,n,len(T))
    V=p.parent(N,T,n)
    del T;gc.collect()
    C=p.reduce0(N,V)
    del V;gc.collect()
    for j in todo:
        W=paired(C,j)
        piv,order=plans[j][-2:]
        D,A=compact(N,E,j,W,piv,True)
        if check:
            from v20rfp68_check import compare
            compare(C,j,D,A,piv)
        if A:
            rays=audit(D,A,list(order),False)
            assert all(a or q>0 for r,a,q in rays)
            store(tile(c,n,j),A)
            status('tile',c,n,j,len(A),len(rays))
        else:
            save(checkpt(c,n,j),[{},[]])
            status('zero',c,n,j)
        del W,A,D;gc.collect()


def process(c,n,js=(0,1),prepare=False):
    assert (c,n)in jobs
    make(c,n,js)
    if prepare:return
    for i in js:
        path=checkpt(c,n,i)
        if path.exists():continue
        T=restore(tile(c,n,i))
        piv,order=plans[i][-2:]
        D=p.Pack(p.mask(N,i),E,piv,7).D
        status('run',c,n,i,len(T),order)
        os.environ['RMV_FOLD']='0'
        V,P=p.push(D,T,order)
        save(path,[V,P])
        status('done',c,n,i,V)
        del T,V,P;cacheclear();gc.collect()


def complete(prepare=False):
    from v20rfp68_tri import triangle
    for c,n in jobs:
        if (c,n)in ((1,-2),(6,-1)):
            process(c,n,prepare=prepare)
            continue
        for i in (0,1):
            if checkpt(c,n,i).exists():continue
            if not i and (c,n)!=(1,0):process(c,n,(i,),prepare)
            else:triangle(c,n,False,prepare,i)
            cacheclear();gc.collect()
    if not prepare:
        from v20rfp68_merge import collect
        collect()


if __name__=='__main__':
    for name in sys.argv[1:]:
        just=name.startswith('pack')
        case=name[4:]if just else name
        if case=='all':complete(just)
        else:
            c,n,*js=map(int,case.split(','))
            process(c,n,js or (0,1),just)
