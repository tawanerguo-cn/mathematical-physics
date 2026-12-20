from v18powers import *
def unsafe(r):
    x=r[1];w=weights(r);d=measure(r)
    H=defaultdict(zero)
    for c,k,e,p in blocks(False):
        G=np.array([list(map(int,m))for m,v in p.terms()])
        for a,g in maps5:
            f=den(e,a);v=sum(w[i]for i in f)-d
            if v<=0:continue
            y=[w[a[1<<i|1<<j]]for i,j in edges]
            val=G@y
            if val.min()>=v:continue
            assert val.min()==v-1
            P=C.from_dict({m:t for (m,t),j in zip(p.terms(),val)if j<v})
            H[c,k,f]+=P.compose(*g)/12
    return {k:p for k,p in H.items()if p}
def den_lead(r):
    W=weights(r)
    return {m:sum(g for g,(i,j),x in zip(G,edges,r[1])if (m>>i&m>>j&1) and x==w)for m,w in W.items()}
def analyse(j,r):
    t=unsafe(r);B=den_lead(r)
    print(j,len(t),len(set(e for c,k,e in t)),sorted(set(str(B[m])for c,k,e in t for m in e)),flush=True)
if __name__=='__main__':
    for j,r in enumerate(directions()):
        if j in (4,5,7,8,9,10):analyse(j,r)
