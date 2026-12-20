"""Reduce an individual 7/15 support at arbitrary N, from supplied or archived rows.
This is an integral API, not a claim that the complete N>1 spectrum has been run.
"""
from v20rfseven_vector import *
from v20rfseven_rows import MASKS
def reduce(N,p,K,inputs,show=False,pack=5,mode='auto'):
    """inputs yields (I,J,rows) with optional last rho power, as in group_rows."""
    assert isinstance(N,int)and N>=0
    p=tuple(p);K=tuple(K)
    if cycle(p):raise ValueError('use v20rfbeam_core for poles on both detector legs')
    A=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    nums=Counter()
    for I,J,rows in inputs:
        if I not in MASKS or tuple(sorted(set(J)))!=K:continue
        for c,j,x,d,n,h,*aux in rows:
            if tuple(i for i,t in enumerate(d)if t<0)!=p:continue
            assert N<=-degree(I,J,x)<=2*N
            if 4 in p and N:assert aux,'the regulated stream is required'
            r=aux[0]if aux else 0
            if not r:nums[c]+=1
            if r>int(4 in p):continue
            z=A[c][I,J,tuple(x),tuple(d),r]
            z[j]+=Q(n,h)
    W={c:{k:Rat([t[j]for j in range(max(t)+1)])for k,t in B.items()}for c,B in A.items()}
    D,R=independent(W,sorted(W))
    if not D:return {c:({},{})for c in nums}
    X=[W[c]for c in D]
    if 4 in p:T=reduce4all(Raw(p,K),X,show,pack,mode=='source')
    else:T=regularall(p,K,X,show,mode,pack)
    B=dict(zip(D,T))
    return {c:tuple(sumkeys((q,B[i][j])for i,q in rel.items())for j in (0,1))for c,rel in R.items()}
def spool(N,name,**kw):
    M=manifest(N)['groups'][name]
    reg=bool(N and 4 in M['p'])
    def items():
        for _,I,J,c,T in read(name,N,reg):
            yield I,J,((c,*t)for t in T)
    return reduce(N,M['p'],M['K'],items(),**kw)
if __name__=='__main__':
    from v20rfseven_guard import install
    install()
    U=spool(int(sys.argv[1]),sys.argv[2],show=True)
    print(json.dumps(U,indent=1,default=str))

