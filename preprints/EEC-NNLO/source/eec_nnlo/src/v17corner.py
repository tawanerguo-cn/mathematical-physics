"""Exact projective integrals for overlapping simplex denominators in RRq."""
from v17exact import *
@lru_cache(None)
def pair(i,j,p,q,h):
    assert 0<i<p+h and 0<j<q+h and i+j<p+q+h,(i,j,p,q,h)
    # (k+1)_{h-1} B(k+i,p+h-i) B(k+j,q+h-j)/(h-1)!
    c=Q(factorial(p+h-i-1)*factorial(q+h-j-1),factorial(h-1))
    powers=Counter(range(i,p+h));powers.update(range(j,q+h));powers.subtract(range(1,h))
    a=w=res=0
    for x,e in powers.items():
        if e<=0:continue
        t=c*prod(Q(b-x)**(-m) for b,m in powers.items()if b!=x)
        if e==2:
            w+=t;a-=t*sum(Q(1,k*k)for k in range(1,x))
            t*=-sum(Q(m,b-x)for b,m in powers.items()if b!=x)
        res+=t;a-=t*sum(Q(1,k)for k in range(1,x))
    assert not res
    return a,w
def align(N,D,y):
    n=len(N[0][0])-1
    X=ctx.get(tuple('t'+str(i)for i in range(n))+('z',))
    Y=X.gen(y);Z=X.gen(n)
    F=[(unpack(X,f),q)for f,q in D]
    H=[(f,q)for f,q in F if not f.degrees()[n]and not f.degrees()[y]]
    if len(H)<2:return convert(N,D,y),None
    c=next(q for f,q in F if f==Y+1)
    b=next(q for f,q in F if f==Y*Z-Y-1)
    g=next((q for f,q in F if f==Z),0)
    A,h=max(H,key=lambda u:len(u[0]))
    rest=[(f,q)for f,q in F if f.degrees()[y]and f!=1+Y and f!=Y*Z-Y-1]
    if rest:
        (B,d),=rest;assert B==A*(1+Y)-Z*Y
    else:d=0
    def vertices(f):
        assert all(w==1 for m,w in f.terms())
        return sorted(m[:y]+m[y+1:]for m in supp(f))
    V=vertices(A);assert len(V)==n
    mat=fmpz_mat([list(u)+[1]for u in V])
    assert abs(mat.det())==1
    T=fmpq_mat(mat).transpose().inv();J=set(range(n))
    shift=np.zeros(n-1,dtype=int);ex=h+d;cuts=[]
    for f,q in H:
        if f==A:continue
        v=vertices(f);k=next(tuple(a-b for a,b in zip(v[0],u))for u in V if all(tuple(a-b+c for a,b,c in zip(l,v[0],u))in V for l in v))
        cut={V.index(tuple(a-b for a,b in zip(l,k)))for l in v}
        shift+=q*np.array(k);cuts.append((cut,q));ex+=q
    def norm(a,K):
        u=sum(a[i]for i in K)
        return Q(prod(factorial(a[i]-1)for i in K),factorial(u-1))if K else Q(1)
    coef=defaultdict(lambda:0)
    for m,w in N:
        j=m[y];assert 0<j<c+b+d
        src=list(map(int,np.array(m[:y]+m[y+1:-1])-shift))+[ex]
        a=list(map(int,(T*fmpq_mat([[u]for u in src])).entries()))
        assert min(a)>0,(a,H)
        if d:
            (K,p),=cuts;assert 0 not in K and V[0]==(0,)*(n-1)
            I=J-{0}-K;v=sum(a[i]for i in K)-p
            assert v>0
            weight=norm(a,K)*Q(prod(factorial(a[i]-1)for i in I)*factorial(v-1),factorial(h+d-a[0]-1))
            vals=[weight,0];deg=a[0]-1
        else:
            (K,p),(L,q)=cuts;assert K|L==J
            I=K-L;B=L-K;G=K&L
            assert I and B and G
            weight=norm(a,I)*norm(a,B)*norm(a,G)
            vals=[v*weight for v in pair(sum(a[i]for i in I),sum(a[i]for i in B),p,q,h)]
            deg=0
        for k,u in enumerate(vals):
            if u:coef[k,j,m[-1]+1-g,deg]+=u*Q(w)*(-1)**b
    P=[U.constant(0),U.constant(0)]
    for (k,j,i,l),w in coef.items():
        P[k]+=w*r**(j-1)*(1-r)**(c+b+d-j-1)*z**i*t**l*(1-t)**(h+d-l-2 if d else 0)
    return ((b,d),P[0]),((b,d),P[1])
def project():
    data=json.load(gzip.open(root/'results/v17qbeta.json.gz'))
    A=[defaultdict(lambda:U.constant(0))for _ in range(2)]
    for e,ids,M in data:
        for col,u in M.items():
            try:ans=align(*u)
            except Exception:print(e,ids,col);raise
            for i,v in enumerate(ans):
                if v:
                    (b,d),P=v;A[i][col,b,d]+=P
    return A
def solveq():
    return [{c:integrate(G,c)for c in sorted(set(c for c,b,d in G))} for G in project()]
if __name__=='__main__':print(solveq())
