"""Next soft coefficient at any rational interior ray, exact jet arithmetic."""
from fractions import Fraction as Q
from math import prod
from itertools import combinations
from functools import lru_cache
import json
from v5ds import antenna,weights,triple,q,ROOT

class J:
    """A leading coefficient and at most two further known coefficients."""
    __slots__=('k','v')
    def __init__(self,k,*v):
        self.k=k
        if len(v)==1:v=(Q(v[0]),Q(0),Q(0))
        self.v=v
    @staticmethod
    def parts(k,v):
        obj=J.__new__(J)
        obj.k=k
        obj.v=tuple(v)
        return obj
    def __getitem__(self,j):
        if j<self.k:return Q(0)
        return self.v[j-self.k] # Raise rather than extrapolate.
    def __pos__(self):return self
    def __neg__(self):return J.parts(self.k,[-v for v in self.v])
    def __add__(self,v):
        t=asj(v)
        k=min(t.k,self.k)
        m=min(t.k+len(t.v),self.k+len(self.v))
        return J.parts(k,[self[i]+t[i] for i in range(k,m)])
    __radd__=__add__
    def __sub__(self,v):return self+-asj(v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        t=asj(v)
        m=min(len(t.v),len(self.v))
        return J.parts(self.k+t.k,[sum(self.v[i]*t.v[j-i] for i in range(j+1)) for j in range(m)])
    __rmul__=__mul__
    def trim(self):
        i=next(i for i,v in enumerate(self.v) if v)
        return J.parts(self.k+i,self.v[i:])
    def invert(self):
        i=next(i for i,a in enumerate(self.v) if a)
        v=self.v[i:]
        out=[1/v[0]]
        for j in range(1,len(v)):
            out.append(-sum(out[j-i]*v[i] for i in range(1,j+1))/v[0])
        return J.parts(-self.k-i,out)
    def __pow__(self,n):
        if n<0:return self.invert()**(-n)
        if not n:return J(0,1)
        v=self
        for i in range(n-1):v=v*self
        return v
    def __truediv__(self,v):return self*asj(v).invert()
    def __rtruediv__(self,v):return v*self.invert()
    def root(self):
        assert self.k==0 and self.v[0]==1
        out=[Q(1)]
        for j in range(1,len(self.v)):
            out.append((self.v[j]-sum(out[i]*out[j-i] for i in range(1,j)))/2)
        return J.parts(0,out)

def asj(v):
    if isinstance(v,J):return v
    return J(0,v) if v else J(1000,0)

def dak(A,B,C):
    y=B/(A+B)
    rho=(1+4*y*(1-y)*A*B/((A+B+C)*C)).root()
    x=(1+rho+B*(1+rho-2*y)/(A+C))/2
    z=(1-rho+A*(1-rho-2*y)/(B+C))/2
    return x,y,z

def dak2(A,B,C,D,E,F):
    # DAK2 in the (5,3,4,1) order. Here the radicand is 1+O(lambda^2)
    # and neither coefficient multiplying hard legs needs more than order one.
    S=A+B+C+D+E+F
    r=(C+E)/(A+C+E)
    t=D/(B+D+E)
    x=(2*S-(2*C+E)*r-(2*D+E)*t+(A*D-B*C)*(r-t)/F)/(2*(F+A+B))
    y=(-(2*A+E)*r-(2*B+E)*t-(A*D-B*C)*(r-t)/F)/(2*(F+C+D))
    return x,r,t,y

def dot(v,p):
    return sum(a*b for a,b in zip(v,p))

def M(S,n):
    # Dimensionless normalized pair invariants. Weight 2z(1-z).
    p=list(combinations(range(n),2))
    X=[sum(v for v,j in zip(S,p) if i in j) for i in range(n)]
    return sum(v*(1-v/(X[i]*X[j])) for v,(i,j) in zip(S,p))

def mapped(a,b,c):
    return (triple('sa30y5map',a,b,c)+triple('sa30y5map',a,c,b))*M((a,b,c),3)

@lru_cache(None)
def grouped():
    from collections import defaultdict
    terms=defaultdict(q.new)
    for den,p,l,w in q.blocks():terms[den]+=(l+1)*4**p*w
    return [(den,[(tuple(map(int,p)),Q(str(v))) for p,v in pol.to_dict().items()])
            for den,pol in terms.items() if pol]

def hard(t):
    s=tuple(J(i,x) for i,x in zip(weights,t))
    scale=sum(s)
    S=tuple(v/scale for v in s)
    @lru_cache(None)
    def poly(ex):
        return prod(a**i for a,i in zip(t,ex) if i)
    @lru_cache(None)
    def mass(d):
        return sum(A for A,(i,j) in zip(s,q.PAIRS) if (d>>i)&(d>>j)&1)
    val=asj(0)
    for den,mon in grouped():
        P=asj(0)
        for ex,c in mon:P+=J(sum(i*j for i,j in zip(ex,weights)),poly(ex)*c)
        val+=P/prod(mass(d) for d in den)
    return val*(scale**2)*M(S,5)/1024

def order(t):
    s=tuple(J(i,x) for i,x in zip(weights,t))
    a,x,X,b,y,Y,c,u,z,Z=[v/sum(s) for v in s]
    B=antenna('B40i',dict(s12=b,s13=x,s14=X,s34=u,s23=z,s24=Z))
    E=antenna('E40i',dict(s13=x,s14=X,s34=u,s15=b,s35=z,s45=Z))
    G=antenna('G30y5',dict(yau=Z,yab=z,yub=u))
    C=dak(Z,u,z)
    iG=dot(C,(b,X,x))
    jG=dot(C,(c,Y,y))
    iS=(b+X+x-iG).trim()
    jS=(c+Y+y-jG).trim()
    GS=Z+u+z
    A1=antenna('A40',dict(s12=a,s13=iS,s14=iG,s23=jS,s24=jG,s34=GS))
    A2=antenna('A40',dict(s12=a,s13=iG,s14=iS,s23=jG,s24=jS,s34=GS))
    four=M((a,iS,iG,jS,jG,GS),4)
    sd=triple('sd30y5map',iG,iS,GS)
    gl=dot(dak(GS,iS,iG),(jG,jS,a))
    il=jG+jS+a-gl
    T=mapped(il,iG+iS+GS,gl)
    D=dak2(z,Z,x,X,u,b)
    gf=dot(D,(c,y,Y,a))
    qq=c+y+Y+a-gf
    Te=mapped(qq,b+x+X+GS,gf)
    # E40i-B40i starts at lambda^-3 and shares the limiting measurement.
    assert (E-B)[-4]==0
    return (G*(A1+A2)*four/8,G*sd*T/4,E*Te/4)

def jet(t):
    t=tuple(map(Q,t))
    assert sum(t[i] for i in (0,3,6))==1
    assert all(a>0 for a in t)
    assert (t[1]+t[2])*(t[8]+t[9])>t[3]*t[7]
    assert (t[4]+t[5])*(t[8]+t[9])>t[6]*t[7]
    def relabel(i,j):
        axes=(int(i),1-int(i),2+int(j),3-int(j),4)
        return tuple(t[q.PAIRS.index(tuple(sorted((axes[k],axes[l]))))] for k,l in q.PAIRS)
    rows=[order(relabel(i,j)) for i in range(2) for j in range(2)]
    H=hard(t)
    S,I,E=[sum(vs)/4 for vs in zip(*rows)]
    assert H[-4]==E[-4] and S[-4]==I[-4]
    return {k:list(map(str,(v[-4],v[-3]))) for k,v in
            zip(('RR','single','iterated','E40','residual'),(H,S,I,E,H-S+I-E))}

def symmetric():
    return ('1/2','3/4','3/4','1/4','3/4','3/4','1/4','4','1/2','1/2')
def hard_soft(n=1):
    return ((Q(1,4),Q(0),Q(0),Q(1,4)),
            (Q(0),Q(1,3),Q(0),Q(1,3)),
            (Q(-3,5)*n,Q(0),Q(4,5)*n,Q(n)),
            (Q(0),Q(-2,5),Q(-3,10),Q(1,2)),
            (Q(-1,4),Q(-1,3),Q(0),Q(5,12)))

def inv(P):
    return tuple(2*(P[i][3]*P[j][3]-sum(P[i][h]*P[j][h] for h in range(3))) for i,j in q.PAIRS)

def boost(P,t):
    from mpmath import mp
    def m(x):
        return mp.mpf(x.numerator)/x.denominator
    p=[tuple(m(x)*(t if i in (2,3) else 1) for x in v) for i,v in enumerate(P)]
    p=[(mp.matrix(v[:3]),v[3]) for v in p]
    h=sum(v for v,e in p)
    E=sum(e for v,e in p)
    m=mp.sqrt(E**2-mp.fdot(h,h))
    return [((v+h*((mp.fdot(v,h)/(m+E)-e)/m))/m,(e*E-mp.fdot(v,h))/m**2) for v,e in p]

def check(prog):
    import v5ad_limits as v
    from mpmath import mp
    with mp.workdps(72):
        rows=[]
        for P in (None,hard_soft(),hard_soft(2)):
            t=symmetric() if P is None else inv(P)
            result=jet(t)
            scales=[mp.mpf(10)**(-i) for i in (6,9,12)]
            def val(s):
                x=Q(s)
                return mp.mpf(x.numerator)/x.denominator
            pts=[boost(P,x) if P else v.symmetric(x) for x in scales]
            data=v.evaluate(prog,pts)
            cmp=[]
            for x,(h,j,b) in zip(scales,data):
                target=val(result['residual'][1])
                obs=x**3*(h-j-b)
                err=abs(obs-target)
                assert err<3*x
                if cmp:assert err<cmp[-1]['error']/500
                cmp.append(dict(scale=mp.nstr(x,3),coefficient=mp.nstr(obs,30),error=float(err)))
            rows.append(dict(invariants=list(map(str,t)),exact=result,comparison=cmp))
        return rows

if __name__=='__main__':
    import v5ad4,v5ad_limits
    v5ad4.WORK=ROOT/'build/v5ds'
    data=check(v5ad_limits.build(True))
    (ROOT/'results/v5ds_jet.json').write_text(json.dumps(data,indent=2)+'\n')
    for row in data:print(row['exact']['residual'],row['comparison'][-1])
