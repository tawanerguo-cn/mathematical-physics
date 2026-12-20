"""Physical valuations of the unreduced Gaussian fan before extracting numerator weights."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from itertools import combinations,permutations
from collections import Counter,defaultdict
from v20backfan_raw import setup
from v20backfan_faces import data
from v20input import results
import sys,json,numpy as np

def run(cut):
    k=2+int(cut=='RR')
    edges=tuple(combinations(range(k+2),2))
    pi=[]
    for i in (0,1):
        for q in permutations(range(2,k+2)):
            p=(i,1-i,*q)
            pi.append((p,[edges.index(tuple(sorted((p[i],p[j]))))for i,j in edges]))
    counts=Counter();pts={};archive=defaultdict(list)
    for i,(e,M,V,w,s,a) in enumerate(data(cut)):
        ids=[j for j in range(len(V)) if w[j]>0 and a[j]<=0]
        if not ids:continue
        A=np.array([V[j]for j in ids],dtype=np.int64)
        P,n,_=setup(cut,e,M,True)
        def face(j,idx=None):
            out=[m[:n]for m,c in P[j].terms()if sum(m[n:-1])==int(idx is not None) and (idx is None or m[n+idx]==1)]
            return (A@np.array(out,dtype=np.int64).T).min(1)
        C=face(2);D=face(1)
        scale=np.stack([C*0 if j==1 and t==0 else A[:,j-2] if t==1 else C+face(1,idx)-D for idx,(t,j)in enumerate(edges)],axis=1)
        for r,j in enumerate(ids):
            h,p=min((tuple(map(int,scale[r,Q])),p)for p,Q in pi)
            K=(s[j]//w[j],a[j]//w[j],h)
            counts[K]+=1
            pts.setdefault(K,[i,j,p,V[j],e,M])
            archive[K].append([i,j,p])
    out=[]
    for key,u in sorted(counts.items()):
        m,n,h=key
        print(m,n,h,u,pts[key],flush=True)
        out.append([m,n,h,u,pts[key],archive[key]])
    (results/f'v20backfan_patterns_{cut}.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')

if __name__=='__main__':
    for cut in sys.argv[1:]or ['RR','RV']:run(cut)
