"""Z-dependent exact Hermite reduction to finite iterated integrals."""
from ex3_stack import *
from flint import fmpq_poly as Poly,fmpq_mat as Mat,arb,acb,ctx as precision
def Q(value):
    if isinstance(value,fmpq):return value
    from fractions import Fraction
    v=Fraction(str(value))
    return fmpq(v.numerator,v.denominator)
def logarg(F):
    return abs(arb(F)).log()
def primitive(b,f0,f1):
    # FP integral log(abs((1-w)f0+w f1))/(w-b).
    assert b<0 or b>1
    B=arb(b)
    r=(1-1/B).log()
    if f0==f1:return r*logarg(f0)
    if not f0:return r*logarg(f1)+arb(1/b).polylog(2)
    out=r*logarg(f0)
    if not f1:return out-arb(1/(1-b)).polylog(2)
    c=f0/(f0-f1)
    if b==c:return out+r*r/2
    v=acb(1-b/c);u=acb(f1/f0)
    t=u.log()*(1-u/v).log()+(u/v).polylog(2)-(1/v).polylog(2)
    return out+t.real

def angular_seed(V,P,Q,R):
    def eval_(f,t=0):return f.val(P,Q,R,t)
    def one(k):
        if not k:return arb(1)
        if k[0]=='l':return logarg(eval_(k[1]))
        _,b,f=k
        return primitive(eval_(b),eval_(f,0),eval_(f,1))
    return list(map(one,V))

def factor(h):
    return {tuple(f.coeffs()):int(e) for f,e in h.factor()[1]}

class System:
    def __init__(self,z,W,N,tabs):
        self.z=z=Q(z)
        assert 0<z<1
        x=self.x=Poly([0,1])
        @lru_cache(None)
        def mono(i,j,k):return x**i*(1-x)**j*(1-x*z)**k
        def eval_(f,m):
            return sum((mono(int(i),int(j),m-int(j))*n for (i,j,k,l),n in f.terms()),Poly())
        @lru_cache(None)
        def rat_(h):
            m=max(int(h.n.degrees()[1]),int(h.d.degrees()[1]))
            a=eval_(h.n,m);b=eval_(h.d,m)
            g=a.gcd(b)
            return a//g,b//g
        @lru_cache(None)
        def letters(h):
            a,b=rat_(h)
            assert a and b,(a,b,h)
            return list(factor(a).items())+[(k,-e) for k,e in factor(b).items()]
        D=Poly([1]);H=Poly([1]);factors=set()
        for row in N:
            for j,h,n in row:
                factors.update(e for e,_ in letters(h))
        for t in tabs:
            for k,h in t.items():
                num,den=rat_(h)
                H=H*(den//H.gcd(den))
        factors.update(factor(H))
        for f in sorted(factors):D*=Poly(list(f))
        H=H*(D//H.gcd(D))
        B=H//D
        assert D*B==H
        self.D,self.B,self.H=D,B,H
        self.factors=factors=sorted(factors)
        @lru_cache(None)
        def num(f):
            p=Poly(list(f))
            return p.derivative()*(D//p)
        conn=[defaultdict(int) for k in W]
        for i,row in enumerate(N):
            for j,h,n in row:
                for f,e in letters(h):
                    add0=conn[i];add0[j,f]+=n*e
        self.conn=[[(j,f,n) for (j,f),n in row.items() if n] for row in conn]
        self.W=W
        rational=[{i:a*(H//b) for i,v in t.items() for a,b in (rat_(v),)} for t in tabs]
        m=max(H.degree()-1,max(f.degree() for t in rational for f in t.values()))
        # H q = A'D - A D B'/B + B S. Omit x^degB from A fixing its constant.
        dim=m+1
        k=B.degree()
        j=dim-D.degree()
        L=(D*B.derivative())//B
        cs=[x**i for i in range(j+1) if i!=k]
        access=[a.derivative()*D-a*L for a in cs]+[x**i*B for i in range(D.degree())]
        assert len(access)==dim
        self.dim=dim
        V=Mat([[a[l] for a in access] for l in range(dim)]).inv()
        self.primitives=[]
        self.remainders=[]
        for R in rational:
            A={};S={}
            for i in reversed(range(len(W))):
                if i not in R or not R[i]:continue
                assert R[i].degree()<=m
                c=(V*Mat(dim,1,[R[i][l] for l in range(dim)])).entries()
                a=Poly(c[:k]+[0]+c[k:j])
                s=Poly(c[j:])
                assert R[i]==a.derivative()*D-a*L+s*B
                if a:
                    A[i]=a
                    for h,f,n in self.conn[i]:
                        R[h]=R.get(h,Poly())-n*a*num(f)
                if s:S[i]=s
            self.primitives.append(A);self.remainders.append(S)

    def numerical(self):
        def roots(f):
            c,b,*rest=map(arb,f)
            if not rest:return [acb(-c/b)]
            a,=rest
            h=acb(b*b-4*a*c).sqrt()
            return [(-b+h)/(2*a),(-b-h)/(2*a)]
        pts=[];idx={}
        for f in self.factors:
            x=roots(f)
            idx[f]=range(len(pts),len(pts)+len(x))
            pts.extend(x)
        def peval(f,p):
            return sum((acb(c)*p**n for n,c in enumerate(f.coeffs())),acb(0))
        N=[[(j,k,n) for j,f,n in row for k in idx[f]] for row in self.conn]
        dp=self.D.derivative()
        for tab in self.remainders:
            row=[]
            for f in self.factors:
                d=Poly(list(f))
                for j,s in tab.items():
                    r=s%d
                    if not r:continue
                    for k in idx[f]:row.append((j,k,peval(r,pts[k])/peval(dp,pts[k])))
            N.append(row)
        return pts,N
    def edges(self,e):
        # FP coefficients A/B about p=e, sorted by descending pole order.
        x=self.x
        def tr(f):return f(x+e)
        b=tr(self.B)
        n=0
        while not b[n]:n+=1
        b=b.right_shift(n)
        def edge(a):
            a=tr(a);co=[]
            for k in range(n+1):
                co.append((a[k]-sum((co[j]*b[k-j] for j in range(k)),fmpq(0)))/b[0])
            return co[::-1]
        return [{j:edge(a) for j,a in tab.items()} for tab in self.primitives]

if __name__=='__main__':
    precision.dps=45
    V,M,W,N,t=read_stack()
    rows=load()
    for z,P,R in [(Q('1/2'),Q('1/3'),Q('2/5')),(Q('3/4'),Q('4/7'),Q('3/5')),(Q('1/10'),Q('2/3'),Q('5/8'))]:
        y=(1-P)/(1-z*P)
        seed=angular_seed(V,P,y,R)
        for row in rows:
            print([str(sum(arb(h.val(P,y,R,0))*seed[V.index(k)] for k,h in d.items())) for d in row])
    ts=time.time()
    S=System('1/2',W,N,t)
    print('system',time.time()-ts,'B',S.B,'D',S.D,'dim',S.dim)
    print('primitives',list(map(len,S.primitives)),'remainders',list(map(len,S.remainders)))
    pts,mat=S.numerical()
    print('pts',pts,'mat',sum(map(len,mat)),list(map(len,mat[-2:])))
    print('edges',list(map(len,S.edges(0))))
