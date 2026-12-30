"""Double massive angular residue on the all-on-one UV boundary.
x=s1+s2, p=s1 s2, t=1/(1+V), w=1-t.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20input import Q,results
from itertools import permutations
from functools import lru_cache
from collections import Counter,defaultdict
from math import comb
import gzip,json,time
from flint import fmpq_mpoly_ctx as CT
L=CT.get(('x','p','t'))
x,p,t=L.gens();w=1-t
zero=L.constant(0);one=L.constant(1)
@lru_cache(None)
def sy(n):
    if n==0:return 2*one
    if n==1:return x
    return x*sy(n-1)-p*sy(n-2)
@lru_cache(None)
def sym(a,b,c,d):
    z=zero
    for i in range(c+1):
        for j in range(d+1):
            z+=comb(c,i)*comb(d,j)*(-w)**(i+j)*p**min(a+i,b+j)*sy(abs(a+i-b-j))
    return z//L.constant(2)
def build():
    start=time.time()
    D=defaultdict(Q);cases=Counter()
    for c,v,q in map(json.loads,gzip.open(results/'v20backfan_zero.jsonl.gz')):
        if sum(v[i]<0 for i in (6,13,20))!=2:continue
        i,j,k=sorted([v[f*7:f*7+7]for f in range(3)],key=lambda u:u[6])
        assert i[6]==j[6]==-1 and k[6]==0 and k[5]>=0
        assert not any([i[1],i[2],j[1],j[2],k[1],k[3]])
        key=(c,i[0]+i[5],j[0]+j[5],i[3]+i[4],j[3]+j[4],k[0],k[2]+k[4],k[5],v[-2]+i[5]+j[5],v[-1])
        D[key]+=Q(q)*(-1)**((i[5]+j[5]+k[4])%2)
        cases[c]+=1
    A=1-w*x;B=A+w*w*p
    Z=defaultdict(lambda:zero)
    for (c,a,b,d,e,u,m,n,r,l),q in D.items():
        if not q:continue
        assert min(a+1,b+1,d+2,e+2,m+2,r+2)>=0
        Z[c]+=q*sym(a+1,b+1,d+2,e+2)*(1-x)**u*A**(m+2)*(1+t*x)**n*t**(r+2)*w**l
    den=p*B**2*A**2*t**2
    out=[]
    for c,poly in sorted(Z.items()):
        g=poly.gcd(den);N=poly//g;H=den//g
        y=L.constant(list(H.terms())[-1][1])
        N=N//y;H=H//y
        f=N.factor()
        print(c,cases[c],len(N),H.factor(),[(len(v),k)for v,k in f[1]],round(time.time()-start,1),flush=True)
        out.append([c,cases[c],str(N),str(H),str(f)])
    (results/'v20backfan_zero_rr.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':build()
