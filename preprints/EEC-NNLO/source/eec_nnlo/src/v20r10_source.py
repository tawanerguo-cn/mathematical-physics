"""RV (1,0) source jets in homogeneous Dalitz coordinates."""
from collections import Counter,defaultdict
from functools import lru_cache
import gzip,json,os,sys,time
from flint import fmpq as Q,fmpq_poly as P
from v20rmv import lanes,results
from v20kernel import family,colors
def channels():
    return [t for t in lanes() if t[2:4]==(1,0)]
def source(t,top):
    g,i,k,j,E,N,I,sw,w,l=t
    assert l>=2
    M=sum(m<8 for m in E)
    src=family('RV',g)
    tab=defaultdict(Q);count=0
    for c,h,S,nu,d,v in src.terms():
        count+=1
        p,q,x,f,y,r=S
        if sw:q,x,f,y=x,q,y,f
        n=1+p+q+f-M
        if n>top:continue
        assert (d-sum(nu))%2==0
        u=len(N)-2-(d-sum(nu))//2
        tab[c,n,p,q,f,x,y,r,u,*nu,h]+=v
    return count,{k:v for k,v in tab.items() if v}
def path(i,top=0):
    return results/'v20r10_source'/f'm{top}_{i:03}.json.gz'
def write(path,data):
    path.parent.mkdir(exist_ok=True)
    text=json.dumps(data,separators=(',',':')).encode()
    tmp=path.with_suffix('.part')
    tmp.write_bytes(gzip.compress(text,compresslevel=2,mtime=0) if path.suffix=='.gz' else text+b'\n')
    tmp.replace(path)
def read(path):
    text=path.read_bytes()
    return json.loads(gzip.decompress(text)if path.suffix=='.gz'else text)
def produce(lo=0,hi=425,top=0):
    start=time.perf_counter();allrows=channels()
    for i in range(lo,hi):
        name=path(i,top)
        if name.exists():continue
        t=allrows[i]
        count,tab=source(t,top)
        hist=Counter(k[1] for k in tab)
        print(i,t[0],count,dict(hist),round(time.perf_counter()-start,2),flush=True)
        write(name,dict(lane=t,top=top,count=count,rows=[[*k,int(v.p),int(v.q)]for k,v in tab.items()]))
if __name__=='__main__':produce(*map(int,sys.argv[1:]))
