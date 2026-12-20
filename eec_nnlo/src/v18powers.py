from v18scales import *
def measure(r):
    e,d=profile(r)
    assert set(d)<={0,1}
    clusters=set(tuple(k for k in range(5)if k==i or d[edges.index(tuple(sorted((i,k))))])for i in range(5))
    return 2*sum(e)+5-len(clusters)
def weights(r):
    e,x=r
    return {m:min(v for v,(i,j)in zip(x,edges)if m>>i&m>>j&1)for m in range(3,31)if m.bit_count()>1}
def perms(r):
    e,x=r
    return sorted(set((tuple(e[i]for i in p),tuple(x[edges.index(tuple(sorted((p[i],p[j]))))] for i,j in edges))for p in permutations(range(5))))
def powers():
    R=directions();I=[(j,u)for j,r in enumerate(R)for u in perms(r)]
    X=np.array([u[1]for j,u in I])
    L=np.array([measure(u)for j,u in I])
    W=np.array([[weights(u).get(i,0)for i in range(32)]for j,u in I])
    H=[Counter()for r in R]
    for c,k,e,p in blocks(False):
        G=np.array([list(map(int,m))for m,v in p.terms()])
        E=L+(X@G.T).min(1)-W[:,e].sum(1)
        for (j,u),v in zip(I,E):H[j][int(v)]+=1
    for j,h in enumerate(H):print(j,measure(R[j]),len(perms(R[j])),sorted(h.items())[:4])
    return [dict(h)for h in H]
if __name__=='__main__':powers()
