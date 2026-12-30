"""q transport in the quotient by a common spectator asymptote."""
from v20jetF_exact import *
from v20jetF13_boundary import pseudo,boundary,quotient,systems

def transport13(G,seven=False):
    U=boundary(seven)
    C=[[encode(v) for v in sum((Y[k] for Y in U.values()),s.zeros(128,1))] for k in range(N+1)]
    L=systems(seven)[-1]
    W,proj=quotient(seven)
    A=[sparse(v)for v in L]
    @lru_cache(None)
    def backward(w):
        return encode((-1)**len(w)*G(tuple((0,1,-1)[i] for i in w[::-1])))
    H,R=advance(C,A,backward)
    inv0,p0=pseudo(s.ImmutableMatrix(L[0]))
    inv1,p1=pseudo(s.ImmutableMatrix(L[1]))
    i0,i1=sparse(inv0),sparse(inv1)
    check0,check1=sparse(proj*p0),sparse(proj*p1)
    P=sparse(proj)
    for k in range(N+1):
        assert not any(apply(check1,C[k]))
        assert not any(apply(check0,H[k])),(k,[(j,decode(w))for j,w in enumerate(apply(check0,H[k]))if w][:6])
        for i in range(3):R[i][k]=[-x for x in R[i][k]]
        axpy(R[0][k],apply(i0,H[k]),1)
        axpy(R[1][k],apply(i1,C[k]),-1)
        test=[O]*128
        for i in range(3):axpy(test,apply(A[i],R[i][k]),1)
        assert not any(apply(P,test))
    return R

def solve(suffix='',seven=False):
    t=time.monotonic()
    raw=json.loads((results/f'v20jetF13{suffix}_dlog.json').read_text(encoding='utf8'))
    assert all(not Q(col[0]) and not Q(col[1]) for n,J,i,col in raw)
    R=transport13(periods(6),seven)
    print('transported',time.monotonic()-t,flush=True)
    sums=defaultdict(lambda:[O]*7)
    for n,J,i,col in raw:
        j,k=divmod(i,128)
        for a,v in enumerate(col):
            if not Q(v):continue
            for l in range(8-a):
                w=R[j][l][k]*Q(v)
                for key in ((n,tuple(J)),(n,'all'),(0,'total')):
                    sums[key][a+l-1]+=w
    norm=mul(gamma_ratio((-2,),(1,)),[8*(-1)**j for j in range(7)])
    out=[]
    for (n,J),V in sums.items():
        T=mul([decode(v)for v in V],norm)
        out.append(dict(n=n,J=J,b=list(map(str,T))))
        print(n,J,T[-1])
    (results/f'v20jetF13{suffix}_shared.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':solve()
