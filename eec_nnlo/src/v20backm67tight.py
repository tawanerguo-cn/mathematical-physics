"""Tighter numerator filtration via all incident faces of dimension at least four."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67int import *
from v20backface import faces
from v20backrv_faces import tests
from v20input import save_lines
@lru_cache(1)
def rules():return degrees('RV')
def tight(f,V,j,L,n=0):
    low,slopes=rules()[f.idx]
    L0=np.array(low)+n*V[:,1]
    p=faces(V,f.P,L0,slopes,4,1)
    g=[(d,list(r))for d,r in p if j in r]
    if not g or not L:return [],{},0
    base,B,cost,mask=tests(f,V,g,source(f))
    levels=np.array([q[1]for q in L],dtype=np.int64)
    C=np.stack([cost(q[2])for q in L])
    vv=np.array([(*q[3],q[4])for q in L],dtype=np.int64)
    U=np.vstack([V[sorted({j for d,r in g for j in r})]]+[V[r].sum(0)for d,r in g])
    A=(base+U[:,1]*n+C+vv@B.T).T
    budget=np.full(len(L),-1,dtype=np.int64)
    for (d,r),(z,a) in zip(g,mask):
        hit=(A[a]<=0)&np.all(A[z]<=0,axis=0)
        budget[hit]=np.maximum(budget[hit],d-4)
    cost.cache_clear()
    use=np.flatnonzero(levels<=budget)
    H={L[i][:-1]:int(budget[i])for i in use}
    return [L[i]for i in use],H,len(g)
def trial(ids):
    st=time.monotonic()
    for i,j,m,l,h,L in read():
        if i not in ids:continue
        f,V=mfamily('RV',i)
        for n in range(l,1):
            W,H,nf=tight(f,V,j,L,n)
            print(i,j,m,n,nf,len(L),len(W),Counter(H.values()),round(time.monotonic()-st,2),flush=True)
if __name__=='__main__':trial(set(map(int,sys.argv[1:])))
