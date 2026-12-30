"""Select the two t^b faces of the balanced one-loop 4-body channel."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backneg_plan import vertices,chord,eps,plus,rank,shift,move,FLIP
from v20input import colors,results,save_lines
import v20kernel as ker
from flint import fmpq as Q,fmpq_poly as P,ctx
from collections import defaultdict,Counter
from itertools import islice
from functools import lru_cache,cache
from math import prod,comb,factorial
import numpy as np
import time,json,sys,gzip
ctx.threads=1
@cache
def plans(i):
    e,m,r=ker.routes('RV')[i]
    todo=[]
    for s in (0,1):
        H=tuple(move(q,FLIP[s])for q in m)
        E=tuple(move(q,FLIP[s])for q in e)
        d=sum(int(i in (6,9))for i in E)
        for v in vertices(H,2):
            A=[i for i,j in enumerate(v)if not j]
            F=[(i,j,f)for i,j,f,y in chord(H)if v[i]+v[j]+2*y[2]==2]
            if rank([eps(len(H),i)+(0,)for i in A]+[plus(eps(len(H),i),eps(len(H),j))+(1,)for i,j,z in F])<len(H)+1:continue
            assert set(v)<={0,2}
            U=tuple(w//2 for w in v);k=d+len(H)-3-sum(U)
            if k<0:continue
            assert len([(i,j)for i,j,f in F if f in (9,6)])==1
            todo.append((s,H,E,U,k))
    return tuple(todo)
def src(a,b):return results/f'v20backr1single_sel_{a}_{b}.jsonl.gz'
def select(a,b):
    start=time.monotonic();cnt=Counter();minima=Counter();peak=0
    def stream():
        for i in range(a,b):
            pl=plans(i)
            if not pl:continue
            e,m,r=ker.routes('RV')[i]
            f=object.__new__(ker.Family);f.e=e;f.M=m;f.rows=r
            for c in sorted({q[-1]for q in r}):
                gen=f.loop_terms(c)
                while True:
                    J=list(islice(gen,5000))
                    if not J:break
                    cnt['raw']+=len(J)
                    T=np.array([(*p,*u,(n-sum(u))//2)for c,j,p,u,n,w in J],dtype=np.int16)
                    for q,(s,H,E,U,k)in enumerate(pl):
                        ind=shift(s)
                        w=k-T[:,ind[2]]-T[:,ind[3]]-T[:,-1]-T[:,6:-1]@np.array(U)
                        ids=np.flatnonzero(w>=0)
                        if not len(ids):continue
                        minima.update(map(int,w[ids]));cnt['keep']+=len(ids)
                        assert max(w[ids])<=2
                        yield [i,q,c,[[int(w[h]),int(T[h,-1]),[int(T[h,j])for j in ind],J[h][3],J[h][1],str(J[h][5])]for h in ids]]
            if i%60==0:print(i,cnt,minima,round(time.monotonic()-start),usage(),flush=True)
    file=src(a,b)
    save_lines(file,stream())
    print(a,b,cnt,minima,round(time.monotonic()-start),usage(),flush=True)
    file.with_suffix('.json').write_text(json.dumps([cnt,minima]),encoding='utf8')
def records(a,b):
    with gzip.open(src(a,b),'rt',encoding='utf8')as h:
        for line in h:
            i,k,c,rows=json.loads(line)
            yield i,plans(i)[k],c,rows
if __name__=='__main__':
    a,b=map(int,sys.argv[1:3])
    step=int(sys.argv[3])if len(sys.argv)>3 else b-a
    for h in range(a,b,step):
        j=min(b,h+step)
        if not src(h,j).with_suffix('.json').exists():select(h,j)
