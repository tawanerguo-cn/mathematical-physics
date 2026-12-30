"""Integer contractions with the ordered-integral alphabet. NumPy int64
is used only with an a priori bound for each matrix product."""
from v20jettwin_107project import *
def products(T=None):
    if T is None:T=json.loads((results/'v20jettwin_107_project.json').read_text(encoding='utf8'))
    M=[csr(m)for m in connection()[2]]
    Bd=boundary_vectors();Z=np.array(list(Bd.values())).T
    limit=2**63-1
    W=[int(np.max(abs(m).sum(axis=1)))for m in M]
    for t in T:
        # split exact row products if too large
        assert max(map(abs,t[2]))<limit
    for depth in range(6):
        rows=[p for p in T if p[0][1]+depth+1<=6]
        if not rows:continue
        X=np.array([r for k,d,r in rows],np.int64)
        bound=max(sum(map(abs,r))for k,d,r in rows)
        def scan(Y,prefix):
            x=int(np.max(abs(Y)))
            if not x:return
            if len(prefix)<depth:
                assert x*max(W)<limit
                for i,m in enumerate(M):yield from scan(m@Y,prefix+(i,))
                return
            if bound*x<=limit:
                C=X@Y
            else:
                C=X.astype(object)@Y
            for i,j in zip(*np.nonzero(C)):
                (color,n,k,r),d,_=rows[i]
                key=tuple(Bd)[j]
                # Last letter: dlog(1+t+t²) is split into 1/D and t/D.
                yield color,n,key,prefix+(k if k!=3 else 3+r,),Q((-1)**depth*int(C[i,j]),d)
        yield from scan(Z,())
    for (color,n,k,r),d,x in T:
        if k!=1:continue
        for key,v in Bd.items():
            z=sum(int(a)*int(b)for a,b in zip(x,v))
            rho=(-2 if key[1]<2 else 5)+key[0]
            if z:yield color,n,key,(),Q(-z,d*rho*2)

def save():
    tic=perf_counter();table=[]
    for c,n,k,w,v in products():table.append([c,n,k,w,str(v)])
    print(len(table),Counter(len(w)for c,n,k,w,v in table))
    print('h roots',Counter(k[2]for c,n,k,w,v in table))
    print('extra',Counter((j,'last'if i==len(w)-1 else 'middle')for c,n,k,w,v in table for i,j in enumerate(w)if j>=3))
    print('words',len({w for c,n,k,w,v in table}),round(perf_counter()-tic,2))
    with gzip.open(results/'v20jettwin_107_words.json.gz','wt',encoding='utf-8')as f:json.dump(table,f,separators=(',',':'))
if __name__=='__main__':save()
