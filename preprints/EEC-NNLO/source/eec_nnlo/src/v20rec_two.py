"""The remaining four connected rows with masks 5,13/21 and an extra recoil edge."""
from v20rec_joint import *
from v20rec_exact import Poly
from v20rec_kernel import C,ctx,half,B,Sys,Mat,eye,integral,gauss
from v20rec_triple import first_cauchy
ids=(110,116,531,555)
@lru_cache(None)
def weight_moment(j,k,opposite):
    # j=b power, k=U' power. Conditional angular integration including 1/U' or 1/b.
    if j==k==-1:return [((-1,0,0,0,0,0,opposite+1),Q(1))]
    swap=k==-1
    m,u=(j,k) if swap else (k,j)
    out=Counter()
    for p in range(m//2+1):
        t=m-2*p
        fac=comb(m,2*p)*prod(range(1,2*p,2))*2**p
        for q in range(t+1):
            # axis offset U'=V*b+L*(1-b) with V=v or l*r
            g=(t-q if opposite else q)
            key=(-m-1 if swap else 0,g+p,t-g+p,u+p+q,p+t-q,p,0)
            out[key]+=fac*comb(t,q)
    return list(out.items())

@lru_cache(None)
def kernel(y,t,i,j,bshift,opposite):
    # U' is the edge carrying an extra propagator. For opposite switch U -> w-U.
    out=Counter()
    for k,T in detector(tuple(q for q,n in enumerate(y)for _ in range(n))).items():
        R=T*(1-b)**t*U**i*(w-U)**j
        if opposite:R=R.compose(a,l,v,r,b,w-U,Z)
        for exps,q0 in R.terms():
            A,L,V,R0,B0,M,z=map(int,exps)
            for (n,p,q,s0,s1,J,f),g in weight_moment(B0+bshift,M-1,opposite):
                ix=(A,L+q,V+p,R0+q,z,k,n,s0,s1,J,f)
                out[ix]+=q0*g/2**k
    return [(u,m)for u,m in out.items()if m]

@lru_cache(None)
def row_two(m,C,ne):
    A0=m[1];A1=m[2]-C[2];A2=m[3]
    y=m[4:7];p=m[7];q=m[8];s=m[9]
    out=Counter()
    for (A,L,V,R0,z,k,n,b0,b1,J,f),coef in kernel(y,A2,p,q,A1,C[8]):
        key=(m[0]-C[0]+z,A0+A1+A2-z,sum(y)-z,p+q+s-1+z-ne,
             A+A1+A2+s-1,L+A0,V,R0+s,k,n,b0,b1,J,f)
        out[key]+=coef
    return [(key,c)for key,c in out.items()if c]

@lru_cache(None)
def factor_two(A,L,V,R0,k,n,b0,b1,J,f,powb):
    norm=Counter({(1,-1):powb})
    norm.update(beta(1,1,b0,b1))
    norm.subtract(rf(1,k));norm.subtract(rf(1,J))
    if not n:
        norm.update(beta(2,1,A,L))
        den,u=canonical(norm)
        return [((0,0,0,V,R0),den,u)]
    den,u=canonical(norm)
    return [((A+p,-n,f,V,R0),den,u*comb(L,p)*(-1)**p)for p in range(L+1)]

def compile_two(T):
    out=defaultdict(lambda:Q(0))
    for idx,(e,U) in T.items():
        ix,counts,flag=indices(e)
        assert flag and counts[2]==1 and counts[7]+counts[8]==1
        for c,f,p,a0,d0 in U:
            m=tuple(int(p[l])for l in ix)
            for (g,A,B0,M,*tail),v0 in row_two(m,counts,e.count(28)):
                key=(idx,c,g,A,B0,M,-e.count(29)-1,-e.count(30),*tail,f)
                out[key]+=v0*Q(a0,d0)
    print('tensor',len(out),flush=True)
    def gen():
        for key,mul in out.items():
            if not mul:continue
            for q,den,x0 in factor_two(*key[8:]):
                yield ((*key[:8],q),den,x0*mul)
    return clear(list(gen()))

def build():
    from time import perf_counter
    start=perf_counter()
    T=compile_two(read(ids))
    save('two',T)
    print(len(T[1]),T[0].degree(),perf_counter()-start)
    for f in [0,1,2]:
        print(f,sorted({(m,n) for *_,(m,n,g0,i,j) in T[1] if g0==f}))
if __name__=='__main__':build()
