"""p=013. Leaf 02 followed by a two-parent radial Gaussian source at 3."""
from v20treecalc import *
from v20star import pairings,rise
from math import comb,factorial
from itertools import product
ctx.cap=12

class Triangle:
    def __init__(self,I,J):
        self.I=I;self.J=J
        self.p=(0,1,2)if J==(6,)else (0,1,3)
        x,y,r,s,u,v,t,a,d=ring().gens()[:9]
        X=1+x;A=1+a;B=1+d;T=1+r+s;P=1+s*A*B;E=T*X*B+u*d
        J5=r*X*A+x*a; J13=T*X*B-d
        if J==(6,):J5=(1+s)*X*A*B+u*d*A-x*a*B
        self.F=(x,r,s,u,a,d,X,A,B,T,P,E,1+u,J5,J13,v,1-v,y,t)
        self.denom=list(self.F[:13])
        if J and J!=(15,):self.denom.append(J13 if J==(13,) else J5)
        # q=x/X; alpha=1/A, beta=1/B; v is the fractional 2 -> 0 transfer.
        self.x0=[(x,1),(X,-1),(a,1),(A,-1),(1-v,1)]
        self.x1=[(d,1),(B,-1),(X,-1)]
        self.x2=[(y,1),(X,-1),(A,-1)]
        self.x3=[(t,1),(X,-1),(A,-1),(B,-1)]
        self.leaf=[(v,1),(x,1),(X,-1),(a,1),(A,-1)]
        self.k=[(x,1),(X,-1),(A,-1)]
        self.l=[(X,-1),(B,-1)]
        self.det=[(x,1),(X,-2),(P,1),(s,-1),(A,-1),(B,-1)]
        self.poly=[r*X*A+x*a*v,s*X*A*B+x*B+A]
        self.Z0=[(x,1),(X,-1)]
        self.Z1=[(X,-1)]
        self.mults=[self.x0,self.x1,self.x2,self.x3]
        self.keys={fkey(f):i for i,f in enumerate(self.F)}
        self.K=Set(fkey(f)for f in self.denom)
        self.order=[4,0,2,7,3,8]
        self.twist=[(x,4),(X,-8),(a,2),(A,-2),(d,2),(B,-2),(r,1),(s,1),(T,1),
                    (E,-8),(X,8),(B,8),(1+u,2)]+[(f,2*k)for f,k in self.det]
        # x0 and x1 already supply 2 powers of q and 1-q, not four.
        self.twist.extend([(x,-2),(X,4)])
        H={fkey(f):zero(1)for f in self.denom}
        for f,m in self.twist:
            if m:H[fkey(f)]+=Mat([[m]])
        self.D=H
        self.mean=lru_cache(None)(self._mean)
        self.condition=lru_cache(None)(self._condition)
        self.angle=lru_cache(None)(self._angle)

    def mono(self,factors):
        K=[0]*len(self.F)
        for g,n in factors:K[self.keys[fkey(g)]]+=n
        return tuple(K)

    def _mean(self,edges,d):
        x,r,s,u,a,e,X,A,B,T,P,E,Y,J5,J13,v,w,_,_=self.F
        h=Rat([1,1]);tilt=Rat([1+d,-2])
        res=defaultdict(Rat)
        for kinds in product(range(3),repeat=len(edges)):
            n=kinds.count(1)
            if n%2:continue
            m,l,k=kinds.count(0),n//2,kinds.count(2)
            coef=rise(Rat([Q(1,2)]),l)*rise(h,m+l)*rise(tilt,l+k)/rise(h,l)
            V=[(f,-(k+l)*j)for f,j in self.det]
            # p0 = centre+(1-q)D; p1=centre-qD.
            pairs=[]
            for t,(i,j)in zip(kinds,edges):
                if t==1:pairs.append((i,j))
                if t==2:pairs.extend([(i,),(j,)])
            for choice in product(*pairs):
                nn=sum(choice)
                res[self.mono(V+[(x,nn),(X,-len(choice))])]+=coef*(-1)**nn
        return {k:u for k,u in res.items()if u}

    def _condition(self,edges,i,d):
        if i<2:return self.mean(edges,d)
        a=edges.count((i,i))
        jl=tuple((x+y-i)for x,y in edges if (x==i)^(y==i))
        rest=tuple(v for v in edges if i not in v)
        res=defaultdict(Rat)
        r,s=self.F[1:3]
        M=[(f,-(a+len(jl))*k)for f,k in self.mults[i]]
        h=Rat([1,1])
        for pairs,single in pairings(jl):
            j=len(pairs)
            U=M+[(r if i==2 else s,j)]
            for l in range(a+1):
                wt=comb(a,l)*rise(Rat([3-i+j-1,1]),a-l)/2**j
                for tail in product(range(1 if i==2 else 2),repeat=len(single)):
                    legs=tuple(zip(single,tail))
                    for kinds in product(range(1 if i==2 else 3),repeat=l):
                        centers=tuple((j,j)for j in kinds if j<2)
                        repeats=kinds.count(2)
                        # Replace each extra D01 by its tilted radial moment.
                        coef=wt*rise(Rat([1+d,-2]),repeats)
                        t=rest+pairs+legs+centers
                        g=tuple(sorted(tuple(sorted(v))for v in t))
                        V=U+[(f,-repeats*k)for f,k in self.det]
                        if i==2:V+=[(f,(l+len(single))*k)for f,k in self.leaf]
                        else:
                            V+=[(f,(tail.count(0)+kinds.count(0)+repeats)*k)for f,k in self.k]
                            V+=[(f,(tail.count(1)+kinds.count(1)+repeats)*k)for f,k in self.l]
                            V+=[(s,-repeats)]
                        key=self.mono(V)
                        for K,c in self.condition(g,i-1,d+repeats).items():res[plus(key,K)]+=coef*c
        return {k:u for k,u in res.items()if u}

    def _angle(self,D,d):
        V=defaultdict(Rat)
        L=[ang[i]for i,a in enumerate(D)for _ in range(a)]
        for kinds in product(range(3),repeat=len(L)):
            edges=tuple(sorted(((i,i),(i,j),(j,j))[t]for (i,j),t in zip(L,kinds)))
            for K,c in self.condition(edges,3,d).items():V[K]+=c*(-2)**kinds.count(1)
        return {k:c for k,c in V.items()if c}

    def base(self,X,d):
        x,r,s,u,a,l,Y,A,B,T,P,E,H,J5,J13,v,w,_,_=self.F
        n=len(self.I)
        # dX2 dX3 dk dl dL2 in the gauge z0+z1=1 gives q^2(1-q)(1-alpha).
        V=[(x,2),(Y,-5),(a,1),(A,-3),(B,-2),(r,-1),(s,-2),(T,1-n),
           (H,3-n+X[1]),(E,-5),(Y,5),(B,5)]
        for j in self.J:
            if j==5:V.extend([(J5,-1),(Y,1),(A,1)])
            elif j==6:V.extend([(J5,-1),(Y,1),(A,1),(B,1)])
            elif j==15:V.extend([(E,-1),(Y,1),(B,1)])
            else:V.extend([(J13,-1),(Y,1),(B,1)])
        for i,Z in enumerate(self.mults):V+=[(f,(X[i]+(1 if i==2 else 2))*k)for f,k in Z]
        V+=[(f,(-1-d)*k)for f,k in self.det]
        return self.mono(V)

    def expression(self,col=4,data=None):
        from v20jetsch import gamma
        if data is None:data=cases(col)[self.I,self.p,self.J]
        U=defaultdict(Rat)
        for j,X,D,z,idx in data:
            if self.p==(0,1,2):
                X=(*X[:2],X[3],X[2])
                D=(D[1],D[0],D[3],D[2],D[4])
            n=len(self.I);d=n-3-sum(D)
            bare=self.base(X,d)
            p=Rat([0]*j+[z])*Rat(gamma(d+3).coeffs())
            for K,c in self.angle(D,d).items():U[plus(K,bare)]+=p*c
        self.raw={k:t for k,t in U.items()if t}
        return self.expand()

    def expand(self):
        @lru_cache(None)
        def beta(p,k):
            assert p>=0 and k>=0
            return factorial(p)/rise(Rat([1+k,2]),p+1)
        @lru_cache(None)
        def expansion(a,b):
            assert min(a,b)>=0
            x,r,s,u,j,d,X,A,B,T,P,E,H,J5,J13,v,w,_,_=self.F
            out=[]
            for n in range(a+1):
                for i in range(b+1):
                    for k in range(b-i+1):
                        l=b-i-k
                        fac=comb(a,n)*comb(b,i)*comb(b-i,k)
                        terms=[(x,n+k),(v,n),(j,n),(r,a-n),(s,i),
                               (X,a-n+i),(A,a-n+i+l),(B,i+k)]
                        out.append((self.mono(terms),fac))
            return out
        K=self.K
        x,r,s,u,a,d,*_=self.F
        v=self.F[-4]
        L=[(j,K.lookup[fkey(f)]) for j,f in enumerate(self.F)if fkey(f)in K.lookup]
        T=defaultdict(Rat)
        for key,c in self.raw.items():
            p,w,g,h=key[-4:]
            for m,z in expansion(g,h):
                q=plus(key,m)
                t=[0]*K.n
                for i,j in L:t[j]=q[i]
                T[tuple(t)]+=c*beta(q[-4],w)*z
        return {k:v for k,v in T.items()if v}

def run(I,J,show=True):
    R=Triangle(I,J)
    T=R.expression()
    print('expressions',len(R.raw),len(T),flush=True)
    E=vectors(T,8)
    out=normalise(action(R.D,E,R.order,mzv(7),8,show),6)
    print(I,J,out)
    return {str(i):str(v)for i,v in out.items()}

if __name__=='__main__':
    for I,J in [((13,15),(13,)),((13,15,15),())]:
        run(I,J)
