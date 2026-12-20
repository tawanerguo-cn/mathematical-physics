from v19rv import *
from v18frobenius import C,P,half,one,ctx,series,binom
from v18answer import mp,asmp,shape,weighted
from flint import fmpq
import math
def table2():
    return [(c,tuple(k),m,tuple(a),tuple(r),d,fmpq(v))for c,k,m,a,r,d,v in json.load(gzip.open(root/'results/v19rv.json.gz'))]
def evaluator(h,N):
    # acb
    b=h-1
    @lru_cache(None)
    def G(i,j=0):return (i+b*j).gamma()
    def GG(*args):return prod(G(*a)for a in args)
    @lru_cache(None)
    def moment(j,m,a):
        R=4*h if j else C(m)+a*b
        return [half**R*half**i/(R+i) for i in range(N)]
    @lru_cache(None)
    def J(B,Ci,D):
        # small x solution at left and right. Normalization restored at right
        U=one*Ci;V=D+b;W=B+b
        p=G(Ci)*G(D,1)*G(B,1)
        q=G(Ci+B,1)*G(D+B,2)*G(-B,-1)
        r=G(Ci)*G(D,1)*G(Ci+B,1)*G(D+B,2)/G(Ci+D+B,2)
        return (p*series(U,V,1-W,N),q*series(U+W,V+W,1+W,N),r*series(U,V,U+V+W,N))
    @lru_cache(None)
    def F(m,j):
        return binom(4*h-1,N) if not j else binom(m-b-1,N)
    @lru_cache(None)
    def rule(m,first,second):
        A=J(*first);B=J(*second) if second else (P([1]),P([]),P([1]))
        r=one*0
        for i in (0,1):
            for j in ((0,1)if second else (0,)):
                e=m+i*first[0]+(j*second[0]if second else 0)
                M=moment(0,e,i+j-1)
                r+=sum(x*y for x,y in zip(A[i]*B[j]*F(m,0),M))
        r+=sum(x*y for x,y in zip(A[2]*B[2]*F(m,1),moment(1,0,0)))
        return r/G(4,4)
    @lru_cache(None)
    def evaluate(k,m,a,power):
        n=len(k)+1;u=n-2-m;A=u-b
        a0,a1,a2,a3=a
        p,q,r=power
        assert sum(power)==u+1+(k==(3,))
        pref=G(3,3)/G(1,1)**3/G(n+sum(a)-2*u,2)
        if k in [(3,),(2,),(1,1)]:
            spin=G(u,-1)*G(a0+1-u,1)*G(a[n-1]+1-u,1)
            if n==3:spin*=G(a1+1)
            if k==(3,):integ=G(p+1,1)*G(q+1,1)*G(r+1,1)/G(3+sum(power),3)
            else:integ=G(1+p-u,2)*G(1+q,1)*G(1+r,1)/G(4,4)
            return pref*spin*integ
        if k==(2,1):
            return pref*G(a0+1-u,1)*G(q+1,1)*G(r+1,1)*rule(u,(a2+1-u,a1+1,p+1),None)
        assert k==(1,1,1)
        return pref*G(r+1,1)*rule(u,(a3+1-u,a2+1,p+1),(a0+1-u,a1+1,q+1))
    return evaluate
def sums(h,N,tab):
    E=evaluator(h,N)
    V=defaultdict(lambda:C(0))
    for c,k,m,a,r,d,v in tab:V[c,k]+=v*(2*h+2)**d*E(k,m,a,r)
    return V
if __name__=='__main__':
    ctx.prec=196
    t=time.time()
    for N in (60,90):
        v=sums(C('1.018'),N,table2())
        print(N,time.time()-t,flush=True)
        for k,w in sorted(v.items()):print(k,w.str(17))
