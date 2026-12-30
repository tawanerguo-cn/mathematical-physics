"""Contract the fixed end moments with all angular charts of the NLP pentagon cuts 1,2."""
from v20rfourp_run import *
from v20jric_exact import kernel_path
from hashlib import sha256
digest=lambda p:sha256(p.read_bytes()).hexdigest()
target=results/'v20rfourp_sum.json'
@lru_cache(None)
def coefficient(j,idx,g,q):
    K=moments2(j)
    A=reg(g)
    return s.expand(sum(A[h]*K[q-h][idx] for h in range(q+1)))
def contract(j,rows):
    bins=[[]for _ in range(7)]
    for idx,g,V in rows:
        for n,x in enumerate(V[:7]):
            a=s.Rational(x)
            if not a:continue
            for q in range(7-n):
                z=coefficient(j,idx,tuple(g),q)
                if z:bins[n+q].append(a*z)
    return {t-6:s.expand(s.Add(*xs)) for t,xs in enumerate(bins)}
def merge(series):
    return {k:s.expand(sum(row.get(k,0)for row in series))for k in range(-6,1)}
def complete():
    guard(900)
    charts=[];cuts=[];terms=[];numeric={};N=0
    for c in colors:
        C=[]
        for i in (1,2):
            T=[]
            for j in range(3):
                p=path0(i,c,j);ob=json.loads(p.read_text(encoding='utf8'))
                assert (i,c,j)==(ob['i'],ob['c'],ob['j'])
                val=contract(j,ob['rows'])
                charts.append(dict(color=c,i=i,j=j,b=val,records=ob['records'],sha256=digest(p)))
                T.append(val);N+=ob['records']
            W=merge(T)
            assert not any(v.free_symbols for v in W.values()),(i,c,W)
            cuts.append(dict(color=c,i=i,b=W));C.append(W)
            print(c,i,[str(s.N(v,10))for v in W.values()],flush=True)
        A=merge(C)
        terms.extend([[c,0,0,k,str(v)] for k,v in A.items() if v])
        numeric[c]={k:str(s.N(v,36))for k,v in A.items()}
    save(target,dict(scope='E containing 7, N=(0,1,3,7,15), cuts i=1,2 only, including Gram descendants',
        normalization='b=-epsilon, Born a^3 dz, z^(3b) stripped, A3_RV_b before factor 16',
        powers=list(range(-6,1)),input_sha256=digest(srcfile),kernel_sha256=[digest(kernel_path(j))for j in range(3)],
        records=N,terms=terms,by_cut=cuts,by_chart=charts,numeric=numeric))
    print(target.name,N,digest(target))
if __name__=='__main__':complete()
