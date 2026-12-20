"""Streaming hard-loop sources for W^n, n=-1,0 at the m=2 endpoint."""
from v20rfguard import guard
if __name__=='__main__':guard(875)
from v20backr2_chart import *
from v20input import save_lines,Q
from v20kernel import family
from itertools import islice
import numpy as np,gzip,sys

def path(i):
    return results/f'v20backr2_src_{i}.jsonl.gz'

@cache
def axes():
    A=defaultdict(list)
    for i,j,kind,n,p,N,E in families():
        (_,M),rev,sw=key(kind,N,E)
        h=sw*int(kind=='D')
        p=tuple((h,1-h,2+sw,3-sw)[k]for k in p)
        E=tuple(sorted(relabel((h,1-h,2+sw,3-sw),e)for e in E))
        ind=tuple(K.index(relabel(p,e))for e in K)
        # p maps old labels to new, and is an involution.
        H=(0,0,0,1,1,1)if kind=='T'else(0,0,1,1,0,0)
        d=1-sum(e in ((6,10,12,14)if kind=='T'else(6,9))for e in E)
        A[i].append((j,kind,M,E,rev,ind,n,H,d))
    return A

def generate(i):
    F=family('RV',i)
    S=axes()[i];U=[defaultdict(Q)for row in S]
    Z=Counter()
    for col in sorted(set(row[-1]for row in F.rows)):
        gen=F.loop_terms(col)
        while True:
            raw=list(islice(gen,6500))
            if not raw:break
            Z['raw']+=len(raw)
            M=np.array([r[2]for r in raw],dtype=np.int16)
            for z,(j,kind,N,E,rev,ind,n,H,d)in enumerate(S):
                deg=M[:,ind]@np.array(H,dtype=np.int16)+d
                assert min(deg)>=n,(i,j,n,min(deg))
                for l in np.flatnonzero(deg<=0):
                    c,h,m,v,x,w=raw[l]
                    a=len(N)-2-(x-sum(v))//2
                    if rev:v=v[::-1]
                    U[z][c,h,int(deg[l]),a,tuple(m[k]for k in ind),v]+=w
    def lines():
        for row,T in zip(S,U):
            yield ['axis',*row[:4]]
            for k,w in T.items():
                if w:
                    Z[row[1],k[2]]+=1
                    yield [*k,str(w)]
    dst=path(i)
    tmp=dst.with_suffix('.part')
    save_lines(tmp,lines());tmp.replace(dst)
    return Z

def run(lo=0,hi=1016):
    t=time.monotonic();Z=Counter()
    for i in sorted(axes()):
        if i<lo or i>=hi or path(i).exists():continue
        Z.update(generate(i))
        if i%25==0:print(i,round(time.monotonic()-t,2),Z,flush=True)
    print('done',round(time.monotonic()-t,2),Z)

def read(i):
    with gzip.open(path(i),'rt',encoding='utf8')as f:
        for line in f:
            a=json.loads(line)
            if a[0]=='axis':
                _,j,kind,N,E=a
                N=tuple(N);E=tuple(E)
            else:
                c,h,n,A,m,v,w=a
                yield j,kind,N,E,c,h,n,A,tuple(m),tuple(v),Q(w)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
