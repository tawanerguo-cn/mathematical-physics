"""Single-jet angular UV boundary, before the projective U(3) average."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_same import angular,energy,mu
from v20input import results,save_lines,Q
from collections import defaultdict,Counter
from itertools import permutations
from functools import lru_cache
import json,gzip,time
# t=1/(1+V), w=1-t. Repeated for i=1,2,3:
# s_i, 1-s_i, t+w*s_i, 1-w*s_i, X_i, Y_i, R_i=Y_i+t*s_i
def mapping(m):
    v=[0]*23
    I=[i for i in range(3) if m>>(i+1)&1]
    assert I
    if len(I)<3:
        k=I[0]if len(I)==1 else 3-sum(I)
        if m<16:
            if len(I)==1 or m&1:
                v[7*k+(4 if len(I)==1 else 6)]=1
                v[-1]=-1
                if len(I)==1:v[-2]=1
            else:v[7*k+5]=1
        else:
            v[7*k+int(len(I)>1)+2*(m&1)]=1
            v[-2]=-1
            if not m&1:v[-1]=1
    elif m==15:v[-1]=-1
    elif m>16:
        v[-2]=-1
        if not m&1:v[-1]=1
    return tuple(v)
W=tuple(mapping(m)for m in mu)
def canon(v):
    parts=sorted(v[i:i+7]for i in (0,7,14))
    return tuple(parts[0]+parts[1]+parts[2])+tuple(v[-2:])
def base():
    tm=time.time()
    rows=defaultdict(Q)
    for k,c,j,v,P in map(json.loads,gzip.open(results/'v20backfan_same.jsonl.gz')):
        if k!=2 or j or P[0]=='0':continue
        h=[0]*23
        h[0]=h[7]=h[14]=1
        h[-1]=3
        for a,w in zip(v,W):
            if a:
                for i,z in enumerate(w):
                    if z:h[i]+=a*z
        rows[c,canon(h)]+=Q(P[0])
    rows={k:q for k,q in rows.items()if q}
    print(len(rows),Counter(c for c,t in rows),Counter(sum(int(x<0)for i,x in enumerate(t[:-2])if i%7>=4)for c,t in rows),time.time()-tm,flush=True)
    print([(min(v),max(v))for v in zip(*(t for c,t in rows))],flush=True)
    save_lines(results/'v20backfan_zero.jsonl.gz',([c,t,str(q)]for (c,t),q in sorted(rows.items())))
    return rows
if __name__=='__main__':base()
