"""The 416 FFf overlapping rows through [epsilon]."""
from v20jetmix_exact import (s,defaultdict,lru_cache,encode,decode,sparse,apply,axpy,advance,
                              periods,N,O,results,Q,gamma_ratio,mul,word_numeric)
from v20jetF_boundary import boundary,systems
import json,time

def inv(M):
    U=s.Matrix.hstack(*M.nullspace())
    V=s.Matrix.hstack(*M.T.nullspace()).T
    P=U*(V*U).inv()*V
    return sparse((M+P).inv()-P),sparse(P)
def transport(G):
    U=boundary()
    C=[[encode(v) for v in (i+j)]for i,j in zip(U[5],U[6])]
    L=systems()[-1]
    A=[sparse(v) for v in L]
    @lru_cache(None)
    def backward(w):
        return encode((-1)**len(w)*G(tuple((0,1,-1)[i] for i in w[::-1])))
    H,R=advance(C,A,backward)
    from v20jetF_boundary import left_boundary
    V=left_boundary()
    for k in range(N+1):
        z=[encode(v) for v in V[5][k]+V[6][k]]
        assert z==H[k],(k,[(j,decode(a-w)) for j,(a,w)in enumerate(zip(z,H[k])) if a!=w][:4])
    print('independent q=0 check',64*(N+1),flush=True)
    i0,p0=inv(L[0])
    i1,p1=inv(L[1])
    for k in range(N+1):
        assert not any(apply(p1,C[k]))
        assert not any(apply(p0,H[k])),(k,apply(p0,H[k])[:6])
        for i in range(3):R[i][k]=[-x for x in R[i][k]]
        axpy(R[0][k],apply(i0,H[k]),1)
        axpy(R[1][k],apply(i1,C[k]),-1)
        test=[O]*64
        for i in range(3):axpy(test,apply(A[i],R[i][k]),1)
        assert not any(test)
    return R

def solve():
    st=time.monotonic()
    raw=json.loads((results/'v20jetF_dlog.json').read_text(encoding='utf8'))
    G=periods(N)
    print('periods',time.monotonic()-st,flush=True)
    R=transport(G)
    print('transport',time.monotonic()-st,flush=True)
    sums=defaultdict(lambda:[O]*(N+1))
    for n,J,i,col in raw:
        j,k=divmod(i,64)
        for a,v in enumerate(col):
            if Q(v):
                for l in range(N+1-a):
                    t=R[j][l][k]*Q(v)
                    for key in ((n,tuple(J)),(n,'all'),(0,'total')):
                        sums[key][a+l]+=t
    pref=mul(gamma_ratio((-2,),(1,)),[8*(-1)**i for i in range(N+1)])
    vals={k:mul([decode(v) for v in row],pref) for k,row in sums.items()}
    from mpmath import mp
    mp.dps=62
    numbers={}
    for symbol in set().union(*(x.free_symbols for row in vals.values() for x in row)):
        w=tuple(-1 if a=='M' else int(a) for a in str(symbol)[1:])
        t=word_numeric(w,255)
        assert abs(word_numeric(w,230)-t)<mp.mpf('1e-55')
        numbers[symbol]=s.Float(str(t),58)
    rows=[]
    for (n,J),row in vals.items():
        e=[v*(-1)**(j-5) if j>=5 else v*((-1)**(5-j)) for j,v in enumerate(row)]
        rows.append(dict(n=n,J=J,exact=[str(v)for v in e],
                         numeric=[str(s.N(v.subs(numbers),40)) for v in e]))
    out=dict(scope='FFf, I=15 or 15,15. Overlapping pair contribution only.',
             powers=list(range(-5,2)),variable='epsilon',terms=rows)
    (results/'v20jetF_shared.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('time',time.monotonic()-st,next(r for r in rows if r['n']==0))
if __name__=='__main__':solve()
