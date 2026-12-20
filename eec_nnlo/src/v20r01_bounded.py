"""Memory-bounded RV01 front end for higher Taylor orders.

Divide by individual variables inside FLINT, so that neither the extraction of
G,D powers nor the polar integration materializes a large Python dictionary.
Accumulate one colour at a time and serialize additive blocks of bounded size.
"""
from v20rfguard import guard
if __name__=='__main__':guard(935)
from v20r01_next import (run,path,coefficient,rows,folder,save_lines,lift,
                          packed,one,zero,G,D,t,b,rising,selected,time,sys)
from v20kernel import routes
from itertools import islice

def split(F,N):
    out={}
    for q in range(N+1):
        if not F:break
        F,K=divmod(F,G)
        for j in range(1+2*(N-q)):
            if not K:break
            K,p=divmod(K,D)
            if p:out[q,j]=p
    return out

def polar(Z,a):
    h=max(0,int(Z.degrees()[2]))
    A=1-a[3]+b
    B=1-a[4]+b
    out=zero
    for i in range(h+1):
        Z,C=divmod(Z,t)
        if C:out+=C*(rising(A,i)*rising(A+B+i,h-i))
    assert not Z
    return h,out

def store(g,i,E,N,I,low,n):
    p=path(n)/f'f{g}.gz'
    if p.is_file():return
    tic=time.monotonic()
    source=folder(n)/f's{g}.gz'
    if not source.is_file():
        tmp=source.with_suffix('.part')
        save_lines(tmp,rows(g,i,E,N,I,low,n));tmp.replace(source)
    def entries():
        yield [g,n]
        colors=sorted({v[-1]for v in routes('RV')[g][-1]})
        for col in colors:
            for k,a,d,h,F in coefficient(g,E,N,I,n,col,split,polar):
                terms=iter(F.terms())
                while True:
                    batch=[(packed(w[:2]+w[3:6]),str(v))for w,v in islice(terms,30000)]
                    if not batch:break
                    yield [list(map(int,k)),int(a),int(d),int(h),batch]
                del F
            if len(colors)>1:print('colour',g,col,round(time.monotonic()-tic,2),flush=True)
    tmp=p.with_suffix('.part')
    save_lines(tmp,entries());tmp.replace(p)
    lift.cache_clear()
    print('z',n,'family',g,p.stat().st_size,round(time.monotonic()-tic,2),flush=True)

if __name__=='__main__':
    run(int(sys.argv[1]),list(map(int,sys.argv[2:])),batch=8,writer=store)
