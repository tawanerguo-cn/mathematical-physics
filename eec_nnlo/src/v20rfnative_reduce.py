"""Batch native groups one by one before the common transport in t."""
import json, sys, time, gzip
from collections import Counter
from v20rfnative import native,project,pack,results
from v20jetmix_reduce import reduce_all
from v20input import save_lines

def file(N,J):
    key='_'.join(map(str,J)) or '0'
    return results/f'v20rfnative_{N}_J{key}.jsonl.gz'

def reduce_table(T,verbose=False):
    A=reduce_all(T,verbose=verbose)
    return [(o,J,c,i,list(map(str,v.coeffs())))for (o,J,c,i),v in sorted(A.items())]

def batches(N,again=False):
    t=time.monotonic()
    for J,P in native(N):
        x=file(N,J)
        if x.exists() and not again:
            with gzip.open(x,'rt',encoding='utf8') as f:
                D=json.loads(next(f))
                assert D['count']==len(P) and len(list(f))==D['reduced']
            continue
        T=project(pack((7,13),J,P))
        print('input',J,len(P),len(T),flush=True)
        raw=reduce_table(T,True)
        rec=dict(N=N,I=(7,13),J=J,count=len(P),colors=Counter(p[0] for p in P),
                 patterns=len(set(tuple(p[3])for p in P)),projected=len(T),reduced=len(raw))
        save_lines(x,[rec,*raw])
        print('done',J,len(raw),round(time.monotonic()-t,1),flush=True)

def read(N):
    D=[];rows=[]
    for J,P in native(N):
        with gzip.open(file(N,J),'rt',encoding='utf8') as f:
            v=json.loads(next(f))
            A=[json.loads(line) for line in f]
            assert len(P)==v['count'] and len(A)==v['reduced'] and tuple(v['J'])==J
            D.append(v)
            rows.extend(A)
    return D,rows

if __name__=='__main__':batches(int(sys.argv[1]),'--again'in sys.argv)

