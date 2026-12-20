"""Group 65. Isolated four-face checkpoints and exact Born-normalized sum."""
import sys,gzip,json,gc
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
import os
if __name__=="__main__":os.environ.update(RMV_PROJECT="1",RMV_HORNER="1",RMV_FOLD="0")
from flint import ctx
ctx.threads=1;ctx.cap=16
import v20rmv_pinch as pin
import v20rmv_hard as hard
from v20rmv_hard import Q,Poly,colors,status,cacheclear,results,best,groups,restore,store
from collections import Counter,defaultdict
import sympy as s
root=results.parent/'build'/'v20rfpent65'
rawpath=hard.dest/'raw65.gz'
final=results/'v20rmv_00_65_0.json'
NN,EE=list(groups())[65]
ids=[r[0]for r in groups()[NN,EE]]
assert NN==(0,1,5,7,15) and not EE
def save(p,x):
    f=p.with_suffix('.part')
    f.write_text(json.dumps(x,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    f.replace(p)
def read(p):return json.loads(p.read_text(encoding='utf8'))
def raw(c=None,n=0):
    if not rawpath.exists():hard.cached(NN,EE,65)
    T={}
    with gzip.open(rawpath,'rt',encoding='utf8')as file:
        for l in file:
            if c is not None and not l.startswith('['+str(c)+','):continue
            j,P,V,u,f=json.loads(l)
            if P[0]<=n:T[j,tuple(P),tuple(V),u]=Poly([Q(x)for x in f])
    return T
def plans():return {j:best(pin.mask(NN,j),EE)for j in range(4)}
def tasks():
    if not rawpath.exists():
        hard.cached(NN,EE,65);gc.collect()
    counts=Counter()
    with gzip.open(rawpath,'rt',encoding='utf8')as file:
        for l in file:
            c,P,V,u,f=json.loads(l)
            for n in range(P[0],1):counts[c,n]+=1
    return counts
def checkpt(c,n,j):return root/f'{c}_{n}_{j}.json'
def tile(c,n,j):return root/f'{c}_{n}_{j}_tile.gz'
def process(c,n,faces):
    root.mkdir(parents=True,exist_ok=True)
    pl=plans()
    need=[j for j in faces if not checkpt(c,n,j).is_file()]
    pack=[j for j in need if not tile(c,n,j).is_file()]
    if pack:
        T=raw(c,n)
        status('start',c,n,len(T),pack)
        D=pin.parent(NN,T,n)
        del T;gc.collect()
        C=pin.reduce0(NN,D)
        del D;gc.collect()
        for j in pack:
            V={k:C.pop(k)for k in list(C)if k[0]==j}
            if c in (0,1,2)and n==0:
                from v20rfpent65_pack import compact
                A,B=compact(NN,EE,j,V,pl[j][2])
            else:A,B=pin.packface(NN,EE,j,V,pl[j][2])
            status('tile',c,n,j,len(B),usage())
            assert B
            store(tile(c,n,j),B)
            del A,B,V;gc.collect()
        del C;gc.collect()
    for j in need:
        if j in (0,2):
            from v20rfpent65_beta import evaluate
            evaluate(c,n,j)
            continue
        if j==1:
            from v20rfpent65_cut import main
            main(c,n);continue
        if j==3:
            from v20rfpent65_ratio import main
            main(c,n);continue
        raise ValueError(j)
def total():
    D=defaultdict(int);plan=plans();profile=[]
    L=tasks();missing=[]
    for c,n in sorted(L):
        for j in range(4):
            path=checkpt(c,n,j)
            if not path.exists():
                missing.append((c,n,j));continue
            V,P=read(path)
            for h,t in V.items():D[c,n,int(h)]+=s.sympify(t)
            profile.append([c,n,j,P])
    if missing:
        status('missing',len(missing),missing[:5]);return
    terms=[[colors[c],n,0,j,str(y)]for (c,n,j),q0 in sorted(D.items())if(y:=s.expand(q0))]
    obj=dict(N=NN,E=EE,plan=plan,ids=ids,limit=0,terms=terms,profiles=profile)
    if final.exists():assert read(final)['terms']==terms
    else:save(final,obj)
    status('finished',final.name,len(L),len(terms))
if __name__=='__main__':
    for r in sys.argv[1:]:
        if r=='all':
            jobs=tasks()
            for c,n in sorted(jobs,key=jobs.get):process(c,n,range(4))
        else:
            c,n,*faces=map(int,r.split(','))
            process(c,n,faces or range(4))
    total()

