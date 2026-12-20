"""Direct simple-ray residues of the bare RV back-to-back m=6 and 7 sectors."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backrv_jet import project,source
from v20backbeta import beta_chain,typ
from v20backgamma import matrix
from v20backface import degrees
from v20mellin import mfamily,directions
from v20mfan import base,info
from v20input import results,colors
from flint import fmpq as Q,fmpq_poly as Poly,fmpq_mpoly_ctx as Ctx
from collections import Counter,defaultdict
from itertools import product
from functools import lru_cache
from math import prod,gcd,factorial
import sys,json,gzip,numpy as np,time,gc
def save(s,a):
    p=results/('v20backm67'+s+'.json');tmp=p.with_suffix('.part')
    tmp.write_text(json.dumps(a,separators=(',',':'))+'\n',encoding='utf8');tmp.replace(p)
def records():
    for i,((e,M,V),(L,S))in enumerate(zip(directions('RV'),degrees('RV'),strict=True)):
        for j,(r,l,s)in enumerate(zip(V,L,S)):
            if r[1]<0 and -s in (6*r[1],7*r[1])and l<=0:
                yield i,j,-s//r[1],l,tuple(e),tuple(M),tuple(r)
def initial(P,v,drop=1):
    n=len(v);X=Ctx.get(tuple('v'+str(j)for j in range(n)if j!=drop))
    a=[]
    for p in P:
        L=[(sum(u*int(w)for u,w in zip(v,m)),tuple(map(int,m[:drop]+m[drop+1:-1])),Q(c))for m,c in p.terms()]
        z=min(t[0]for t in L)
        a.append(X.from_dict({m:c for x,m,c in L if x==z}))
    return a
def fn(a):return [str(q)for q in a]
def audit():
    A=[];C=Counter();ff=Counter();start=time.perf_counter()
    for i,j,m,l,e,M,r in records():
        p=base('RV',e,M);B,S,w=info('RV',np.array(directions('RV')[i][2]),e,M,p)
        assert S[j]==-m*r[1]
        f=initial(p,r);q=beta_chain(f)
        tag=tuple(typ(h)for h in f)
        C[m,l,len(r),bool(q)]+=1
        if not q:ff[m,tag]+=1
        A.append([i,j,m,l,r,fn(f),q[0]if q else 0])
    print('count',len(A),C,'bad',len(ff),sum(ff.values()),ff.most_common(15),time.perf_counter()-start)
    save('_audit',dict(rows=A))
if __name__=='__main__':audit()
