"""Two detector triples in each z^(N-1+3b) coefficient of the RR open angle.
All input rows use the original K units and b=-epsilon.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from time import monotonic
import gzip,json
from v20rfour import group_rows,generate,path,degree,save_lines,Q,results
from v20jetdbl_cut import split,kind,colors

GROUPS=((7,11),(7,11,15),(7,11,15,15))

def source(N):
    if path(N).exists():rows=group_rows(N)
    else:rows=generate(N,groups=GROUPS)
    for I,J,P in rows:
        if I in GROUPS:
            assert set(J)<={7,11}
            yield I,J,P

def filename(N,tag,ext='json'):
    return results/f'v20rfdbl_{N}_{tag}.{ext}'

def save(N,tag,x):
    filename(N,tag).write_text(json.dumps(x,indent=1)+'\n',encoding='utf8')

def load(N,tag):
    return json.loads(filename(N,tag).read_text(encoding='utf8'))

def splitrows(N):
    """Retain the parent multiplicity k of H separately for checking original sectors."""
    start=monotonic()
    counts=defaultdict(Counter)
    T=defaultdict(lambda:defaultdict(Q))
    for I,J,P in source(N):
        k=I.count(15)
        for c,j,X,D,a,d in P:
            X,D=tuple(X),tuple(D)
            assert N<=-degree(I,J,X)<=2*N
            assert sum(v<0 for v in D)<=2 and min(D)>=-1 and D[-1]>=0
            counts[I,J][colors[c]]+=1
            if k==0 or sum(v<0 for v in D)<2:
                T[k,kind(I,D),I,J][c,j,X,D]+=Q(a,d)
        if k:
            for (i,u,x,m,c,j),v in split({(k,J):P})[0].items():
                assert degree(i,u,x) in range(-2*N,-N+1)
                T[k,kind(i,m),i,u][c,j,x,m]+=v
    record=[]
    def rows():
        for key in sorted(T):
            P=[[c,j,x,m,int(v.p),int(v.q)]for (c,j,x,m),v in sorted(T.pop(key).items())if v]
            if not P:continue
            record.append([*key,len(P),Counter(colors[c]for c,*_ in P)])
            yield (*key,P)
    save_lines(filename(N,'split','jsonl.gz'),rows())
    obj=dict(N=N,source=[[I,J,sum(v.values()),v]for (I,J),v in sorted(counts.items())],
             rows=sum(map(lambda v:sum(v.values()),counts.values())),split=record)
    save(N,'groups',obj)
    print('input',obj['rows'],'elapsed',round(monotonic()-start,2),flush=True)
    for line in record:print(*line,flush=True)
    return obj

def records(N,tag=None,original=None):
    fn=filename(N,'split','jsonl.gz')
    if not fn.exists():splitrows(N)
    with gzip.open(fn,'rt',encoding='utf8')as fp:
        for line in fp:
            k,t,I,J,P=json.loads(line)
            if (tag is None or t==tag)and (original is None or k==original):
                yield k,t,tuple(I),tuple(J),P

def rows(N,tag,original=None,col=None):
    for k,t,I,J,P in records(N,tag,original):
        for c,j,x,d,a,u in P:
            if col is None or col==c:yield k,I,J,c,j,tuple(x),tuple(d),Q(a,u)

if __name__=='__main__':
    import sys
    splitrows(int(sys.argv[1])if len(sys.argv)>1 else 1)

