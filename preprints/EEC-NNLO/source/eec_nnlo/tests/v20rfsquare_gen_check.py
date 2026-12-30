"""Independent reconstruction of the shift polynomials on two exact admissible points."""
from v20rfsquare_gen import *
from v20rfsquare import groups,results,cname
from v20jet4 import ang
from collections import Counter
import json

def sample(kind,i):
    # Coordinates in the triangular cluster frame. The algebra only needs the unit sums.
    b,s,t=(Q(2,17),Q(2,5),Q(5,13))if i==0 else (Q(-3,29),Q(7,11),Q(3,7))
    def parts(x,z):return tuple(Q(j,z)for j in (*x,z-sum(x)))
    y=parts((3+i,5),13);U=parts((7,3+i),17);V=parts((3,2+i),11)
    perm=(0,1,2,3)if kind==7 else(0,2,3,1)
    outside=perm[-1]
    T=s*(1-t)/(1-s*t)
    x={a:s*v for a,v in zip(perm,V)};x[outside]=1-s
    S={}
    for j,a in enumerate(perm[:3]):
        S[tuple(sorted((a,outside)))]=(1-T)*U[j]
        for k in range(j+1,3):S[a,perm[k]]=T*y[3-j-k]
    assert sum(S.values())==1 and sum(x.values())==1
    D0=S[0,1]/(x[0]*x[1])
    D={k:r/(x[k[0]]*x[k[1]]*D0)for k,r in S.items()}
    assert D[0,1]==1
    A=[sum(x[l]*D[tuple(sorted((a,l)))]for l in range(4)if a!=l)for a in range(2)]
    A+=[1/D0,T/(s*D0)]
    Z=(b,)+tuple(x[j]for j in range(4))+tuple(D[p]for p in ang)
    table=[{k:r**k for k in range(-12,20)}for r in Z]
    def ev(P):
        out=defaultdict(Q)
        for c,j,X,D,n,d in P:
            f=Q(n,d)
            for k,tbl in zip((j,*X,*D),table):f*=tbl[k]
            out[c]+=f
        return {k:v for k,v in out.items()if v}
    return (b,s,t,y,V,U),A,ev

def shifts(N,j,m,extra,b,A):
    """Direct binomial coefficient at physical distances, prior to inserting cluster variables."""
    def C(x,n):
        v=Q(1)
        for i in range(n):v=v*(x-i)/(i+1)
        return v
    r=N+j-3-extra
    alpha=1+N+3*b
    W=[C(alpha,i)for i in range(r+1)]
    y=Q(0)
    for i in range(r+1):
        for l in range(r-i+1):
            k=r-i-l
            y+=W[i]*W[l]*C(-5-N-8*b,k)*A[0]**i*A[1]**l*A[2]**k
    return y*C(Q(-m),extra)*A[3]**extra

def rawcheck():
    samples={(kind,i):sample(kind,i)for kind in (7,13)for i in (0,1)}
    checks=0
    for (kind,i),(R,A,ev)in samples.items():
        for N in range(5):
            for j in (2,3):
                for m in (0,1):
                    for extra in range(N+j-3+1):
                        val=eval_shifts(N,j,kind,m,extra,*R)
                        assert val==shifts(N,j,m,extra,R[0],A),(N,j,kind,m,extra,val,A)
                        checks+=1
    data=seeds(1);total=0;colors=0
    for idx,I,J,T in groups(1):
        total+=len(T)
        for a in (0,1):
            R,A,ev=samples[I[0],a]
            ref=ev(T);out=defaultdict(Q)
            for j,i,K,U in data:
                if i!=I or len(K)>len(J):continue
                extra=len(J)-len(K)
                w=eval_shifts(1,j,I[0],len(K),extra,*R)*R[1]**extra
                if not w:continue
                for c,f in ev(U).items():out[c]+=w*f
            assert ref=={k:r for k,r in out.items()if r},(idx,ref,out)
            colors+=len(ref)
    return dict(input_rows=total,shift_checks_N0_to_N4=checks,comparisons_N1=colors)

def periodcheck():
    R=Reduce(6);s=seeds(1)
    f=json.loads(cname(1,146).read_text(encoding='utf8'))
    I,J=tuple(f['I']),tuple(f['J'])
    expected=defaultdict(R.zero)
    for x in f['rows'].values():
        if x['c']==3:
            for a,h,l,v in x['periods']:expected[a,h,l]+=R.pack(list(map(Q,v)))
    got=at(1,I,J,3,R,s)
    for key in set(got)|set(expected):
        assert not R.nonzero(got.get(key,R.zero())-expected[key]),key
    return dict(i=146,c=3,nperiods=len(got),match='exact rational jets through b^5')

if __name__=='__main__':
    data=dict(shifts=rawcheck(),alternate=periodcheck())
    print(data,flush=True)
    (results/'v20rfsquare_N1_gen.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')

