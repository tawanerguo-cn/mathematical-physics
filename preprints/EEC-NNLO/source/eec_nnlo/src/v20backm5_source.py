"""Bare RV backward, primitive rank-one slopes m=5 in detector coordinates."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
import gzip,json,sys,time
from collections import defaultdict,Counter
from itertools import combinations
from flint import fmpq as Q,fmpq_poly as P
from v20input import results,colors
from v20kernel import family
from v20rfseven_guard import usage
def read(path):
    return json.loads(gzip.decompress(path.read_bytes())if path.suffix=='.gz'else path.read_bytes())
def write(path,v):
    path.parent.mkdir(exist_ok=True)
    data=json.dumps(v,separators=(',',':')).encode()
    part=path.with_suffix('.part')
    part.write_bytes(gzip.compress(data,compresslevel=2,mtime=0)if path.suffix=='.gz'else data+b'\n')
    part.replace(path)
def lanes():
    raw=read(results/'v20backfan_raw_RV.json.gz')
    rows=read(results/'v20backfan_patterns_RV.json')
    out=[]
    for m,n,h,count,pt,items in rows:
        if m!=5:continue
        assert h==[0,-2,0,2,0,-2]and n in (-1,0)
        for i,j,p in items:
            E,M,V,w,s,d=raw[i]
            v=V[j];N=len(M)
            assert (w[j],s[j],d[j])==(2,10,2*n)
            def tr(m):return sum(1<<p[a]for a in range(4)if m>>a&1)
            A=tuple(x for x,z in zip(map(tr,M),v[-N:]) if z==-1)
            B=tuple(x for x,z in zip(map(tr,M),v[-N:]) if z==1)
            rev=any(x&4 for x in A)
            if rev:A,B=tuple(15^x for x in A[::-1]),tuple(15^x for x in B[::-1])
            assert all(not(x&4) for x in A) and B in ((),(15,))and len(A)+len(B)==N
            assert A[0]==0
            out.append((i,j,n,tuple(p),tuple(map(tr,E)),A,B,rev))
    return sorted(out)
edges=tuple(combinations(range(4),2))
def path(i):return results/'v20backm5_source'/f'{i:03}.json.gz'
def select(idx):
    ti=time.perf_counter();tally=Counter()
    for r,row in enumerate(lanes()):
        i,j,lo,p,E,A,B,rev=row
        if r not in idx or path(r).exists():continue
        T=defaultdict(Q)
        mp=tuple(edges.index(tuple(sorted((p[x],p[y]))))for x,y in edges)
        el=-sum(g in (5,12,7,13,14)for g in E)+E.count(6)
        f=family('RV',i);nr=0
        for c,l,S,mu,d,w in f.loop_terms():
            nr+=1
            v=[0]*6
            for z,hh in zip(mp,S):v[z]=hh
            _,u2,q,D,a,r23=v
            if rev:mu=mu[::-1]
            o=mu[-1]+1 if B else 0
            n=3+D-u2-r23-el+o
            assert n>=lo,(row,n,el,v,mu)
            g=E.count(6)-D
            if n>0 or g<=0:continue
            k=len(A)+len(B)-2-(d-sum(mu))//2-o
            assert (d-sum(mu))%2==0
            a+=r23-E.count(10)-E.count(12)-E.count(14)
            q-=E.count(9)
            T[c,l,n,k,g,a,q,r23,o,*mu[:len(A)]]+=w
        t=[[*key,str(z)]for key,z in T.items()if z]
        write(path(r),dict(lane=row,raw=nr,data=t))
        if t:tally[lo]+=1
        if r%10==9 or nr>80000:
            print(r,i,nr,len(t),tally,round(time.perf_counter()-ti,1),int(usage()[1]),flush=True)
def inspect():
    stat=Counter();tally=Counter();geos=Counter()
    for r,row in enumerate(lanes()):
        if not path(r).exists():continue
        d=read(path(r));i,j,lo,p,E,A,B,rev=row
        tally['lanes',lo]+=1
        if d['data']:tally['active',lo]+=1
        tally['raw']+=d['raw'];tally['kept']+=len(d['data'])
        for c,l,n,k,g,a,q,z,o,*mu in d['data']:
            stat[n,k,o]+=1
            geos[A,B,E.count(11)]+=1
    print(tally,stat,len(geos),sorted(geos.items()))
if __name__=='__main__':
    if sys.argv[1]=='run':select(range(*map(int,sys.argv[2:]))if len(sys.argv)>2 else range(1000))
    inspect()
