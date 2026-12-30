"""Keep only the requested internal masks in an independent local cache."""
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
from v20rfour import group_rows,generate,degree,results,path,ROOT,Q
import json,os,gzip
work=ROOT/'build'/'v20rfone'
work.mkdir(exist_ok=True,parents=True)
masks=((),(7,),(7,7),(13,),(13,13))
def source(N=1):
    cache=work/f'v20rfone_{N}.jsonl.gz'
    file=path(N)
    if not cache.exists() or file.exists() and cache.stat().st_mtime < file.stat().st_mtime:
        tmp=cache.with_suffix('.new')
        if file.exists():data=group_rows(N)
        else:data=generate(N,groups=masks)
        with gzip.open(tmp,'wt',encoding='utf8') as f:
            for i,(I,J,P)in enumerate(data):
                if I not in masks:continue
                f.write(json.dumps([i,I,J,P],separators=(',',':'))+'\n')
        os.replace(tmp,cache)
    with gzip.open(cache,'rt',encoding='utf8')as f:
        for s in f:
            i,I,J,P=json.loads(s)
            yield i,tuple(I),tuple(J),P
def paired(D):
    u,v,e,f,g=D
    return min(sum(j<0 for j in q)for q in [(u,e,g),(v,f,g)])>=2
def alive(I,D):
    if not I:return paired(D)
    if I[0]==7:return sum(D[i]<0 for i in (1,3,4))>=2
    return min(D[2:4])<0
def index(N=1):
    C=Counter();pair=defaultdict(set);single=defaultdict(set);c0=Counter()
    for i,I,J,P in source(N):
        for c,k,X,D,n,d in P:
            C[I,c,alive(I,D)]+=1
            if I and I[0]==7:
                p=tuple(j for j,r in enumerate(D)if r<0)
                c0[p,tuple(J),degree(I,J,X),len(I)-sum(D)]+=1
            if not alive(I,D):continue
            if not I:pair[J].add(tuple(v+2+(j<2)for j,v in enumerate(X)))
            if I and I[0]==13:
                u,v,e,f,m=D
                swap=e!=-1
                if swap:u,v,e,f=v,u,f,e
                a,w,y,r=X
                t=[l for l in J if l not in (5,13)]
                A=2+len(t)-w-degree(I,J,X);B=3+w
                single[J,swap].add((A,B,f,len(I)-1-u-v-m,v,m))
    print(C)
    for J,T in pair.items():print('pair',J,len(T),list(map(min,zip(*T))))
    for J,T in single.items():print('one',J,len(T),list(map(min,zip(*T))),list(map(max,zip(*T))))
    print('7',set(t[0]for t in c0),'A=',set(t[-1] for t in c0),'degree',set(t[2]for t in c0))
if __name__=='__main__':index()

