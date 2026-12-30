"""Restartable low-memory pentagon solver. Aggregates source coefficients
one colour at a time, checkpoints each Laurent/angular tag independently.
"""
from v20rfguard import guard
if __name__=='__main__':guard(865)
from v20backr2_bulk import *
import traceback

def checkpoint(g):return results/f'v20backr2_progress_{g:03d}.json'
def columns(kind,N):
    # Only rows that survived source grouping can affect the endpoint.
    S=set(groups()[kind,N])
    cols=set()
    for i in sorted({i for i,j in S}):
        with gzip.open(path(i),'rb')as f:
            active=False
            for line in f:
                if line.startswith(b'["axis"'):
                    active=(i,json.loads(line)[1])in S
                elif active:cols.add(int(line[1:line.index(b',')]))
    return sorted(cols)

def raw_col(kind,N,c):
    S=set(groups()[kind,N])
    T=defaultdict(Poly)
    start=f'[{c},'.encode()
    for i in sorted({i for i,j in S}):
        with gzip.open(path(i),'rb')as f:
            active=False
            for line in f:
                if line.startswith(b'["axis"'):
                    _,j,_,_,E=json.loads(line)
                    active=(i,j)in S
                    if active:offset=tuple(E.count(k)for k in E0[1:])
                elif active and line.startswith(start):
                    _,h,k,A,m,v,q=json.loads(line)
                    p=tuple(u-t for u,t in zip((*m[1:],0,0,0,0),offset))
                    T[c,k,p,A,tuple(v)]+=Poly([0]*h+[Q(q)])
    return {k:v for k,v in T.items()if v}

def compact_transform(kind,N,raw,filtertag=None):
    # Clear large temporary Taylor dictionaries at regular intervals.
    T=defaultdict(lambda:defaultdict(Poly))
    def clear():
        terms.cache_clear();series.cache_clear()
        taylor.cache_clear();scheme.cache_clear()
    for i,k in enumerate(sorted(raw,key=lambda k:(k[1],k[2],k[3]))):
        if i and i%6500==0:clear()
        c,n,p,A,v=k;w=raw.pop(k)
        H=2*A-len(N)-sum(v)
        for m,tag,h,t,r,x in terms(kind,N,n,p,A):
            if filtertag and filtertag!=tag:continue
            D,order,K,conv=scheme(kind,N,tag)
            u=conv(h+plus(v,t)+(H,-A-r))
            T[c,m,tag][u]+=w*series(x,K)
        if i%100==0 and mem()>680:clear()
    clear();gc.collect()
    return T

def job(g,show=False):
    if output(g).exists():return
    kind,N=list(groups())[g];st=time.monotonic()
    p=checkpoint(g)
    state=json.loads(p.read_text())if p.exists()else dict(cols=columns(kind,N),done=[],vals={})
    def write():
        q=p.with_suffix('.part')
        q.write_text(json.dumps(state,separators=(',',':'))+'\n',encoding='utf8')
        q.replace(p)
    print('begin',g,kind,N,state['cols'],flush=True)
    for c in state['cols']:
        if c in state['done']:continue
        A=raw_col(kind,N,c)
        print('raw',g,c,len(A),mem(),round(time.monotonic()-st,2),flush=True)
        T=compact_transform(kind,N,A)
        print('table',[(k,len(v))for k,v in T.items()],mem(),round(time.monotonic()-st,2),flush=True)
        for k in sorted(T):
            col,n,tag=k
            tab=T.pop(k);key=str(k)
            if key in state['vals']:continue
            D,order,K,conv=scheme(kind,N,tag)
            if kind=='T':assert order.index(0)<order.index(1)
            v=engine(D,tab,order,K,show)
            ans=[]
            if v:
                P=common(tag,K)
                out=[sp.expand(sum(v[i]*P[j-i]for i in range(j+1)))for j in range(K+1)]
                ans=[col,n,tag,order.index(0)<order.index(1),[[j-K,str(q)]for j,q in enumerate(out)if q]]
            state['vals'][key]=ans;write()
            del tab;gc.collect()
            print('tag',g,k,mem(),round(time.monotonic()-st,2),flush=True)
        state['done'].append(c);write()
        gc.collect()
    entries=sorted(v for v in state['vals'].values()if v)
    dest=output(g)
    tmp=dest.with_suffix('.part')
    tmp.write_text(json.dumps(dict(i=g,kind=kind,N=N,entries=entries),separators=(',',':'))+'\n',encoding='utf8')
    tmp.replace(dest)
    print('done',g,len(entries),mem(),round(time.monotonic()-st,1),flush=True)

if __name__=='__main__':
    for g in list(map(int,sys.argv[1:]))or list(range(67,len(groups()))):
        try:job(g)
        except Exception:traceback.print_exc()
