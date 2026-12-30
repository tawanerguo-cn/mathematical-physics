"""Stream 5d RV faces with all contributions inherited from 6-, 7- and 8-cofaces."""
from v20backrv_int import *
from itertools import groupby
from operator import itemgetter

def route(a,b):
    for i,group in groupby(read(),key=itemgetter(0)):
        if i<a:continue
        if i>=b:return
        sources=[];adj=[];pool=defaultdict(dict)
        for _,d,r,rows in group:
            if d==5:sources.append((r,rows));continue
            adj.append((d,set(r),{(c,j,m,v,h)for c,j,m,v,h,w in rows}))
            # identical weights may occur from both orientations
            local=defaultdict(Q)
            for c,j,m,v,h,w in rows:local[c,j,m,v,h]+=w
            for s,w in local.items():
                if s[1] and w:assert pool[s[1]].setdefault(s,w)==w
        lookup={tuple(r):rows for r,rows in sources}
        if adj:
            # A 5d face with only b-positive numerators may itself be absent.
            joints={tuple(r):d for d,r in dictfaces()[i] if d==5}
            for r in joints:
                if any(set(r)<=rr and any(s[1] for s in src) for d,rr,src in adj):
                    lookup.setdefault(r,[])
        for r,rows in sorted(lookup.items()):
            high={}
            for d,rr,entries in adj:
                if not set(r)<=rr:continue
                for s in entries:high[s]=max(high.get(s,0),d-5)
            current=rows+[(*s,pool[s[1]][s])for s in sorted(high)if s[1]and s in pool[s[1]]]
            if current:yield i,r,current,high
@lru_cache(None)
def dictfaces():
    return dict(json.loads(filename('face.json').read_text(encoding='utf8'))['inputs'])
def target(a,b):return filename('five_%s_%s.jsonl.gz'%(a,b))
def prepare5(a,b):
    t0=time.perf_counter();p=psutil.Process();cnt=Counter()
    def stream():
        prev=-1
        for i,r,L,high in route(a,b):
            if prev!=i:
                f,V=mfamily('RV',i)
                J=source(f);prev=i;gc.collect()
            cols,initial,A=project(f,V[list(r)],5,J,L,high=high)
            cnt['project']+=1
            if cnt['project']%100==0:
                print(i,dict(cnt),round(time.perf_counter()-t0,2),p.memory_info().rss>>20,flush=True)
            if not A:continue
            cnt['retained']+=1
            for c,j in A:cnt[j]+=1
            yield dict(i=i,d=5,r=r,cols=cols,init=list(map(poly,initial)),rows=[
                [c,j,poly(P),Q]for (c,j),(P,Q) in sorted(A.items())])
    save_lines(target(a,b),stream())
    print('batch',a,b,cnt,round(time.perf_counter()-t0,2),flush=True)
def read5(a,b):
    path=target(a,b) if a<708 else filename('adj_%s_%s.jsonl.gz'%(a,b))
    with gzip.open(path,'rt',encoding='utf8') as fp:
        for line in fp:yield json.loads(line)
if __name__=='__main__':
    guard(880)
    lim=list(map(int,sys.argv[1:]))or [0,170,300,430,630,700,708,721,840,870,910,950,1016]
    for a,b in zip(lim,lim[1:]):
        if a>=708:
            from v20backrv_adjoint import job
            job(a,b)
        else:prepare5(a,b)
