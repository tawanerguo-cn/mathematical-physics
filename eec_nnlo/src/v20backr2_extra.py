"""Degree >=5 sources absent from the higher-log truncation.
For a true one-free-gap contribution, both active hard-region powers
must be <=0 at the original numerator monomial. Use the raw loop directly
when neither oriented hard projection is stored.
"""
from v20rfguard import guard
if __name__=='__main__':guard(865)
from v20backr2_source import axes,path
from v20backrad_rvfree import *
from v20kernel import family
import re,gzip
def sources():
    missing=[];cnt=Counter()
    for i,(e,M,R)in enumerate(getlines('RV')):
        plans=tuple(freeplans(e,tuple(M)))
        if not plans:continue
        need=defaultdict(list)
        for j,(a,E,N,u,F,d)in enumerate(plans):
            hits=[]
            for t in range(3):
                if t==u:continue
                H=tuple(map(int,DD[:,t]))
                for v in axes().get(i,()):
                    if tuple(v[-2][v[-4][a[k]]]for k in range(6))==H:
                        assert v[-1]==1-d[t]
                        hits.append(v[0])
            if not hits:missing.append((i,j))
            need[hits[0]if hits else -1].append(j)
        def select(j0,c,nb,m,v,A,w):
            lap=len(M)-2-A
            for j in need[j0]:
                a,E,N,u,F,D=plans[j]
                powers=tuple(m[h]for h in a)
                r=np.array(D)-1-np.array(powers)@DD
                if all(q>=0 for j1,q in enumerate(r)if j1!=u):
                    key=j,c
                    out[key].append([list(map(int,r)),lap,powers,v,nb,str(w)])
                    cnt[u,nb]+=1
        out=defaultdict(list)
        if -1 in need:
            for c,h,S,v,d,w in family('RV',i).loop_terms():
                if h>=5:select(-1,c,h,S,v,len(M)-2-(d-sum(v))//2,w)
        if any(x>=0 for x in need):
            arch=gzip.decompress(path(i).read_bytes())
            lookup={q[0]:q for q in axes()[i]}
            for m in re.finditer(rb'^\[(?:"axis"|\d+,(?:[5-9]|[1-9][0-9]+),)[^\n]*',arch,re.M):
                line=json.loads(m[0])
                if line[0]=='axis':
                    j0=line[1];_,kind,H,E,rev,ind,n,h,d=lookup[j0]
                elif j0 in need:
                    c,nb,k,A,S,v,w=line
                    S0=tuple(S[t]for t in ind)
                    select(j0,c,nb,S0,v[::-1]if rev else v,A,w)
        for (j,c),Y in out.items():yield [i,j,c,Y]
    print('direct plans',len(missing),'high',cnt)
extra=results/'v20backr2_extra.jsonl.gz'
def more():
    with gzip.open(extra,'rt',encoding='utf8')as f:
        for row in f:yield json.loads(row)
if __name__=='__main__':save_lines(extra,sources())
