"""Exact angular dependence of all 39 UV families in the scalar master
basis (1,UU,UV,HU,HV,HUbar,HVbar,H). Six affine angular denominators
in two variables; reduction uses rational arithmetic before any b expansion."""
import json,gzip,time
from collections import defaultdict
from flint import fmpq_mpoly_ctx as Ctx,fmpq as Q
from v20four_sphere import Sphere,Angular,terms,root
ring=Ctx.get(('x','y','g','b','same','opp','Hx','Hy','Hxb','Hyb','H'))
one=ring.constant(1)
class Rat:
    __slots__=('num','den')
    def __init__(self,v,d=one):
        self.num=v if hasattr(v,'terms') else ring.constant(v)
        self.den=d
    def __bool__(self):return bool(self.num)
    def __neg__(self):return Rat(-self.num,self.den)
    def __add__(self,c):
        if not self:return lift(c)
        if not c:return self
        c=lift(c)
        if self.den==c.den:return Rat(self.num+c.num,self.den)
        g=self.den.gcd(c.den)
        a=self.den//g;d=c.den//g
        return Rat(self.num*d+c.num*a,self.den*d)
    __radd__=__add__
    def __sub__(self,c):return self+(-c)
    def __rsub__(self,c):return -self+c
    def __mul__(self,c):
        c=lift(c)
        return Rat(self.num*c.num,self.den*c.den)
    __rmul__=__mul__
    def __truediv__(self,c):
        c=lift(c)
        assert c
        return Rat(self.num*c.den,self.den*c.num)
    def __rtruediv__(self,c):return lift(c)/self
    def __pow__(self,j):
        if j>=0:return Rat(self.num**j,self.den**j)
        return Rat(self.den**(-j),self.num**(-j))
    def reduce(self):
        g=self.num.gcd(self.den)
        a,b=self.num//g,self.den//g
        c=b.leading_coefficient()
        return Rat(a/c,b/c)
def lift(x):return x if isinstance(x,Rat) else Rat(x)
x,y,g,b,same,opp,Hx,Hy,Hxb,Hyb,H=map(Rat,ring.gens())
A=x-g;B=y-g;m=1-x-y+g

class Algebra(Angular):
    def __init__(self):
        lines={5:(1,(0,1,0),True),9:(1,(A,-1,0),True),
               6:(2,(0,0,1),True),10:(2,(B,0,-1),True),
               7:(3,(g,1,1),False),11:(3,(1-m,-1,-1),False)}
        Sphere.__init__(self,lines,(A/2,B/2),(A**2/4,(A*B-2*g*m)/4,B**2/4),None,None)
        self.b=b;self.d=2+2*b
        self.singlecache={};self.rawcache={};self.val={}
    def _single(self,k,j):
        if j==1 and k in (7,11):return H
        return super()._single(k,j)
    def _pair(self,k,p,l,q):
        if p==1 and q==1:
            if l in (7,11):
                idx={5:0,6:1,9:2,10:3}[k]^(2 if l==11 else 0)
                return [Hx,Hy,Hxb,Hyb][idx]
            return same if (k in (5,6))==(l in (5,6)) else opp
        return super()._pair(k,p,l,q)
    def get(self,ds,i=0,j=0):
        key=ds,i,j
        if key not in self.memo:self.memo[key]=self._eval(ds,i,j).reduce()
        return self.memo[key]
def encode(p):
    assert not any(p.degrees()[4:])
    return [[list(map(int,k[:4])),str(q)]for k,q in p.terms()]
def from_data(data):
    def read(p):
        return ring.from_dict({tuple(k)+(0,)*7:Q(w)for k,w in p})
    return [{int(j):Rat(read(a),read(d))for j,(a,d)in r.items()}for r in data['terms']]
def load():
    return from_data(json.loads(gzip.decompress((root/'results/v20four_reduction.json.gz').read_bytes())))
def reduce_all():
    st=time.monotonic()
    basis=Algebra()
    mon,tab=terms()
    values=[(g**a*A**d*B**v*m**e*(A+m)**q*(B+m)**r)for a,d,v,e,q,r in mon]
    accum=[defaultdict(list) for i in range(4)]
    for (den,i,j),cs in tab:
        U=basis.get(den,i,j)
        for c,k,v in cs:
            a=sum(values[h]*Q(r,s)for h,r,s in v)*b**k
            accum[c][den].append(a*U)
    print('angular projections',len(basis.memo),len(tab),time.monotonic()-st,flush=True)
    values=[]
    for row in accum:
        groups=[sum(v).reduce()for v in row.values()]
        q=sum(groups)
        print('reduced',len(q.num),len(q.den),time.monotonic()-st,flush=True)
        terms0=defaultdict(dict)
        for w,c in q.num.terms():
            j=w[4:]
            assert sum(j)<=1
            k=0 if not sum(j)else 1+j.index(1)
            terms0[k][tuple(w[:4])+(0,)*7]=c
        vals={}
        for k,d in sorted(terms0.items()):
            L=Rat(ring.from_dict(d),q.den).reduce()
            vals[k]=[encode(L.num),encode(L.den)]
            print(k,len(L.num),L.den.factor(),flush=True)
        values.append(vals)
    return dict(vars=list(ring.names()[:4]),masters=['1']+list(ring.names()[4:]),
                colors=['G_F','G_A','D_q','E_0'],label='b times angular average. Master variables also include b. Exact b dependence.',terms=values)

if __name__=='__main__':
    data=reduce_all()
    with gzip.GzipFile(str(root/'results/v20four_reduction.json.gz'),'wb',mtime=0)as f:
        f.write(json.dumps(data,separators=(',',':')).encode())
