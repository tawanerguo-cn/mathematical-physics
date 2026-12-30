"""Bounded source blocks of the five-axis marginal, reusable per colour and order."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_beta import *
from v20jthirteen_fast import compact2
from v20r00_taylor import angular,loop,external
from v20r00_angle import fact,shift
from itertools import groupby
def pieces(T,c,n):
    # Group by the complete physical monomial before expanding the angular jet.
    keys=sorted(k for k in T if k[0]==c and k[1][0]<=n)
    chunk={};q=0
    for P,it in groupby(keys,lambda k:k[1]):
        K=list(it)
        m=len(K)*(1,16,200)[n-P[0]]
        if q and q+m>120000:
            yield chunk
            chunk={};q=0
        for k in K:chunk[k]=T[k]
        q+=m
    if chunk:yield chunk
def addcols(A,B):
    for k,v in B.items():
        if k in A:A[k]+=v
        else:A[k]=v
    return {k:v for k,v in A.items()if v}
def clean():
    for f in (angular,loop,external,fact,shift,projected):
        f.cache_clear()
    gc.collect()
def prepare(c,n,tag):
    N,E=list(groups())[70]
    T=cached(N,E,70)
    plan=beta_plan(c,n)
    Z=Pack(triangle,(),plan[2],7)
    D=connection(Z);cap=cap_for(c,n)
    A={}
    for idx,block in enumerate(pieces(T,c,n)):
        name=work/f'{tag}_part{idx}.gz'
        meta=work/f'{tag}_part{idx}.json'
        if meta.is_file():
            item=json.loads(meta.read_text(encoding='utf8'))
            assert item['input']==len(block)
            B=restore(name)if item['output'] else {}
        else:
            report('block',idx,c,n,len(block))
            Y=parent(N,block,n)
            angular.cache_clear()
            _,B=packbeta(Y,plan[2],cap)
            del Y
            B=compact2(B,D)
            if B:store(name,B)
            atomic(meta,dict(input=len(block),output=len(B)))
            clean()
        A=compact2(addcols(A,B),D)
        report('total',idx,len(B),len(A))
        del B
    return D,A,plan
def run(c,n):
    tag=beta_tag(c,n)
    if (work/(tag+'.json')).exists():return
    D,A,plan=prepare(c,n,tag)
    clean()
    ans,prof=push(D,A,plan[-1],tag+'_tiled','strong',extra=1)
    atomic(work/(tag+'.json'),dict(group=70,color=c,n=n,plan=plan,profile=prof,b=ans))
    report('complete',tag,ans)
    cacheclear();clean()
if __name__=='__main__':
    import sys
    for q in sys.argv[1:]:
        if q=='all':
            from v20rnags00 import process
            process(70)
        elif q=='2,0':
            from v20rnags00_high import run_high
            run_high()
        else:run(*map(int,q.split(',')))

