"""Compact angular tables and exact reuse of the spectator integrations."""
from collections import defaultdict
from pathlib import Path
import hashlib,gzip,json,os,sys,gc
import v20endFApoly as P
import v20endFAres as R
import v20endFApoles as tang
import v20endFAvert as vert
from v20rfamix_ang import harmonic,results
from v20rfamix_fast import Layer as Precomputed

original=P.run2
plain=P.Layer
saved=results.parent/'build'/'v20rfamix_right'
signature=hashlib.sha256(b''.join(Path(m.__file__).read_bytes()for m in (P,tang,vert))).hexdigest()
class Packed:
    __slots__=('v',)
    def __init__(self):
        self.v=[None,None]
    def add(self,g,v):
        if self.v[g]is None:self.v[g]=v
        else:self.v[g]+=v
    def tolist(self):
        return [[t[i]if t is not None else 0 for t in self.v]for i in range(P.cap)]

def split(case,idx,R0,S):
    first,second=(P.Set(s[0][0].D) for s in S)
    A=[];B=[];missing=[]
    for j,f in enumerate(P.alphabet(case)):
        k=P.fkey(f)
        if k in first.lookup:A.append((j,first.lookup[k]))
        elif k in second.lookup:B.append((j,second.lookup[k]))
        else:missing.append(j)
    output=defaultdict(dict)
    while R0:
        (g,k),v=R0.popitem()
        if not v:continue
        assert v.prec>=P.cap
        assert not any(k[j]for j in missing)
        a=[0]*first.n;c=[0]*second.n
        for j,l in A:a[l]+=k[j]
        for j,l in B:c[l]+=k[j]
        t=output[tuple(c)]
        a=tuple(a)
        if a not in t:t[a]=Packed()
        t[a].add(g,v)
    return output

def run2(st,keys):
    if st[0].j!=5:return original(st,keys)
    native=tuple(sorted(st[-1].outconn))
    ix={k:i for i,k in enumerate(native)}
    remap=[ix.get(k)for k in keys]
    saved.mkdir(exist_ok=True)
    right=original(st,native)
    def run(W,debug=False):
        assert len(W)==1
        k,u=next(iter(W.items()))
        assert u[0,0]==1 and all(not u[i,0]for i in range(1,P.cap))
        key=signature+str((P.cap,k,st[0].s,st[1].s,len(native)))
        path=saved/(hashlib.sha256(key.encode()).hexdigest()+'.json.gz')
        if path.is_file():
            with gzip.open(path,'rt',encoding='utf8')as f:
                v=json.load(f)
            assert v[0]==key
            T={j:(tuple(d),P.K.from_dict({tuple(t):P.Q(c)for t,c in p}))for j,d,p in v[1]}
            if debug:assert T==right(W,False)
        else:
            T=right(W,debug)
            t=path.with_suffix('.'+str(os.getpid())+'.part')
            with gzip.open(t,'wt',encoding='utf8',compresslevel=1)as f:
                json.dump([key,[[j,d,[[list(map(int,m)),str(c)]for m,c in p.terms()]]for j,(d,p)in T.items()]],f,separators=(',',':'))
            if path.exists():t.unlink()
            else:t.replace(path)
        return {j:(tuple(d[i]if i is not None else 0 for i in remap),p)for j,(d,p)in T.items()}
    return run

def install(fast=False):
    P.split=R.split=split
    P.run2=R.run2=run2
    P.Layer=R.Layer=Precomputed if fast else plain

def do(case,c,fast=False):
    install(fast)
    if case==-2:
        from v20rfamix_face import evaluate
        return evaluate(c)
    if case==-1:
        from v20rfamix_core import evaluate
        return evaluate(c,True)
    return harmonic(case,c,show=False)

if __name__=='__main__':
    for key in sys.argv[1:]:
        do(*map(int,key.split(',')))
        gc.collect()
