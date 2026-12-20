"""Second positive derivative on the two nontrivial pentagon faces."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20r00_chart import setup,order,ring,flags,facts,fkey,Mat,prod,pp
from v20rayform import Set
from v20r00_paths import tops
from collections import Counter
from functools import lru_cache
import v20rmv_pinch as p0
from v20r00_pack import Ctx,Pack
from collections import defaultdict


@lru_cache(None)
def chart(side,j=0,E=(),easy=False):
    # U/B=(1-t)s, V/B=tr. F=(1-t)t G, H=(1-t)(1+s)+t(1+r).
    _,energy,J=setup((0,5,13,15),E,4*j)
    f,t,p,s,r=ring().gens()[:5]
    A,B,C=1+f,1+t,1+p
    x,y,m=((p*f,p,A),(A,p,p*f),(p,A,p*f))[j]
    G=s*r*A*C+x*s+y*r if side else s*((x+m)*r+x)
    if easy:G=r*((m+y)*s+y)if side else m*s*r
    H=1+s+t*(1+r)
    mon=energy[:8]+[[(s,1)],[(s+1,1)],[],[(r,1)],[(r,1)],[(H,1),(B,-1)],[(G,1),(A,-1),(C,-1)]]
    slopes=[2,2,1,2,2,0,0,0,0,0,0,0,0,-2,1]
    D=Counter()
    for k,(L,ex)in enumerate(zip(mon,slopes)):
        if k==6 and 14 not in E or k==7 and 13 not in E:continue
        for pol,n in L:
            for key,d in facts(pol):D[key]+=ex*d*n
    return {k:Mat([[v]])for k,v in D.items()},mon,J


def candidates(side,E=(),easy=False):
    plans=[]
    for j in range(3):
        D,_,_=chart(side,j,E,easy)
        K=frozenset(k for k in D if len(k)>1)
        for seq,co,sig in tops(K,tuple(range(5))):
            bad=sum(q!=(1,)for q in sig[:-1])
            plans.append((bad,prod(co),co,j,seq,sig))
    return sorted(plans)


def reflected(C,i):
    """Bring the left member of the pair to slot 8, keeping slot 9 free."""
    assert i in (0,1,3,4)
    perm=list((1,0,2,4,3,5,7,6,12,11,10,9,8,13)if i>2 else range(14))
    if i in (0,4):
        a=perm.index(8);b=perm.index(9)
        perm[a],perm[b]=9,8
    for (j,a),(lo,z)in C.items():
        if i!=j:continue
        if j==1:yield a,lo,z
        else:yield a,tuple(lo[perm.index(k)]for k in range(13)),z.compose(*(p0.G[k]for k in perm))


def boundary(C,i,side):
    # d = alpha4, alpha3=V-d, so dF/dd=y(U+cB) is positive.
    for a,lo,q in reflected(C,i):
        if not q:continue
        assert not any(lo[8:]) and not q.degrees()[9],(i,a,lo,q.degrees())
        h=0
        while q:
            u=q.subs({str(p0.G[12-side]):0})
            if u:yield a-h-1,h+1,lo,(-u if side else u)
            q=q.derivative(12)-q.derivative(11)
            h+=1


class Triangle(Pack):
    def __init__(self,side,j=0,E=(),easy=False):
        self.easy=easy
        self.chart=j
        self.D,mon,J=chart(side,j,E,easy)
        self.X=K=Set(self.D)
        self.J=K.product(J)[1];self.shift0=K.one[1]
        self.mapping=[]
        for i,L in enumerate(mon):
            if i==6 and 14 not in E or i==7 and 13 not in E:self.mapping.append([])
            else:
                c,k=K.product(L)
                assert c==1
                self.mapping.append([(j,h)for j,h in enumerate(k)if h])
        self.idx=[K.lookup[fkey(g)]for g in ring().gens()[:5]]
        self.C=R=Ctx.get(tuple('v%d'%i for i in range(K.n))+('b',))
        self.B=R.gens()[-1]
        self.rules={}
        for j,k in enumerate(K.keys):
            if len(k)<2:continue
            terms={}
            for u,h in k:
                d=[0]*(K.n+1)
                for l,r in zip(self.idx,u):d[l]=r
                terms[tuple(d)]=h
            self.rules[j]=R.from_dict(terms)

    @staticmethod
    def exps(lo,a,k,shift=1):
        # In the B=1 chart the simplex Jacobian is tc/H^3.
        v=list(lo)+[2*a-3*shift-sum(lo[8:])+k,-a]
        v[1]-=k
        v[3]+=shift-a+lo[11]+lo[12]
        v[4]+=shift-a-k+lo[8]
        v[9]-=k
        return tuple(v)

    def pack(self,C0,i,side,show=True):
        assert self.easy==(i in (0,4))
        R=self.C;g=R.gens();power=6
        maps=[self.conv(self.exps(tuple(int(j==h)for j in range(13)),0,0,0))for h in range(13)]
        neg=[min(v)<0 for v in zip(*maps)]
        inv=sorted((j for j,x in enumerate(neg)if x),key=lambda j:len(self.X.keys[j]))
        assert all(j in self.rules for j in inv)
        refs=[self.rules[j]if x else g[j]for j,x in enumerate(neg)]
        def image(row):
            return prod((refs[j]**a if a>0 else g[j]**(-a)for j,a in enumerate(row)if a),start=R.constant(1))
        arg=[image(row)for row in maps]+[self.B]
        pieces=[];hist=Counter()
        for a,k,lo,z in boundary(C0,i,side):
            e=list(self.conv(self.exps(lo,a,k),True))
            q=z.compose(*arg,ctx=R)
            for j in inv:
                if not q or not q.degrees()[j]:continue
                # Use the reciprocal rule only after the common power is known.
                h=R.constant(0);n=-1
                while q:
                    q,r=divmod(q,g[j])
                    h=h*self.rules[j]+r
                    n+=1
                e[j]-=n;q=h
                while q and e[j]<0:
                    a1,r=divmod(q,self.rules[j])
                    if r:break
                    e[j]+=1;q=a1
            if not q:continue
            t=p0.poch(a,-1)*p0.b/p0.R(p0.Poly([2,3,1]))
            v=p0.Series(t.u.coeffs(),prec=power+1)/p0.Series(t.v.coeffs(),prec=power+1)
            mu=sum((self.B**l*x for l,x in enumerate(v.coeffs())if x),start=R.constant(0))
            q=(q*mu)%(self.B**(power+1))
            if q:pieces.append((tuple(e),q));hist[a]+=len(q)
        if not pieces:return {}
        e,q=self.normalize(pieces)
        if show:p0.status('boundary',i,side,dict(hist),len(q))
        for j in sorted(self.rules,key=lambda j:len(self.X.keys[j])):
            if not q or not q.degrees()[j]:continue
            sub=list(g);sub[j]=self.rules[j]
            h=q.compose(*sub)
            if len(h)<=1.15*len(q):q=h
        out=defaultdict(lambda:Mat(power+1,1))
        for u,y in q.terms():
            out[p0.plus(e,tuple(map(int,u[:-1])))][int(u[-1]),0]=y
        if show:p0.status('packed triangle',side,len(q),len(out))
        return dict(out)


if __name__=='__main__':
    for side in [0,1]:
        print(side,candidates(side)[:8])
