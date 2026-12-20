"""Compare packed partial fractions and last-ray transposition with the unmodified recurrences."""
from v20jetF13_triangle import *
from v20jetF13_pack import compress
from v20jetF13_terminal import reduce_last
from v20jetF13_six import expand_support
from random import Random

def check():
    rng=Random(1627)
    s,a,d=ring().gens()[3],ring().gens()[7],ring().gens()[8]
    F=[s,a,d,1+s,1+s*(1+a),1+s*(1+a*d),1+s*(1+a)*(1+a*d)]
    D={fkey(f):Mat([[n]])for f,n in zip(F,(-1,4,2,-5,2,4,2))}
    L=Stage(D,(3,7,8));Z=mzv(6)
    H,C=L.advance(Z.base,Z)
    K=Set(D)
    T={}
    for _ in range(22):
        key=K.product([(f,rng.randint(-2,2))for f in F])[1]
        T[key]=Mat([[rng.randint(-5,5)]for i in range(9)])
    U=forward(T,L)
    V=forward(compress(expand_support(T,L),L,False),L)
    def sample(t,p,q):
        w=[sum(c*Q(p)**i[7]*Q(q)**i[8]for i,c in f)for f in Set(H).keys]
        return sum((M*prod(z**n for z,n in zip(w,k))for k,M in t.items()),zero(9,C.nrows()))
    for p,q in ((2,3),(5,7),(9,2)):
        assert sample(U,p,q)==sample(V,p,q)
    for left,right in [(0,0),(1,0),(0,2)]:
        A=Mat([[left,1],[0,left]])
        B=Mat([[2,-1],[1,0]])
        G={fkey(s):A,fkey(s+1):B,fkey(s+2):Mat([[right,0],[1,right]])-A-B}
        L=Stage(G,(3,))
        L.out=zero(L.dim,1);L.E=eye(L.dim);L.outconn={}
        V={tuple(rng.randint(-3,3)for k in G):Mat([[rng.randint(-2,2)for j in range(2)]for i in range(9)])for t in range(12)}
        assert reduce_last(V,L)==sum(forward(V,L).values(),zero(9,L.dim))
    print('packed poles and three endpoint tests passed')
if __name__=='__main__':check()
