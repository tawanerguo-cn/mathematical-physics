"""Unaveraged 4-quark H as four exact quadratic-spin coefficient rows."""
from flint import fmpq_mpoly_ctx,fmpq
import v20ab_hsym as hs
from poly_v3 import terms
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
R=fmpq_mpoly_ctx.get(('a','b','u'))
a,b,u=R.gens()
one=R.constant(1);zero=R.constant(0)
class F:
    __slots__=('n','d')
    def __init__(self,n=zero,d=one):
        if not n:self.n,self.d=zero,one
        else:
            h=n.gcd(d)
            self.n,self.d=n//h,d//h
            v=self.d.leading_coefficient()
            self.n,self.d=self.n/v,self.d/v
    def __add__(self,q):
        return F(self.n*q.d+q.n*self.d,self.d*q.d)
    def __mul__(self,q):return F(self.n*q.n,self.d*q.d)
    def swap(self):return F(self.n.compose(b,a,u),self.d.compose(b,a,u))
    def data(self):
        def out(p):return [[int(i),int(j),int(k),int(c.numerator),int(c.denominator)] for (i,j,k),c in p.terms()]
        return [out(self.n),out(self.d)]

def split(p):
    I,L,M,N,O,W=hs.ctx(4).gens()
    q=p.compose(1+W-I-O,L,I-W-L,N,O-W-N,W)
    x=a-u;y=b-u
    B={(0,0):one,(1,0):x/2,(0,1):y/2,(2,0):x*x/4,(0,2):y*y/4,(1,1):x*y/4}
    idx={(2,0):1,(1,1):2,(0,2):3}
    out=[zero]*4
    for (i,j,h,t,k,l),v in q.terms():
        assert h==0
        c=fmpq(v)*a**int(i)*b**int(k)*u**int(l)
        m=(int(j),int(t))
        out[0]=out[0]+c*B[m]
        if m in idx:out[idx[m]]=out[idx[m]]+c/4
    return out
def rational(expr):
    def toflint(p):
        d={m:fmpq(str(c)) for m,c in hs.f.Poly(p,hs.a,hs.b,hs.u).terms()}
        return R.from_dict(d)
    n,d=hs.f.fraction(hs.f.together(expr))
    return F(toflint(n),toflint(d))

def calc():
    w=hs.primitive()
    cols=[hs.La,hs.Lb,hs.Ls,hs.Lu,hs.C,hs.Ra,hs.Rb]
    vec=[1,*cols];zz=dict.fromkeys(cols,0)
    rows=[[F() for _ in vec] for _ in range(4)]
    for label,i,j,p in hs.blocks():
        t=split(p)
        for k,Y in enumerate(vec):
            e=w[label].xreplace(zz) if not k else hs.f.diff(w[label],Y)
            if not e:continue
            val=rational(e)
            for h,s in enumerate(t):
                if s:rows[h][k]=rows[h][k]+F(s,16*u*a**i*b**j)*val
    B=[F() for j in range(4)]
    for k,p in terms(4)[0].items():
        for i,f in enumerate(split(p)):
            B[i]=B[i]+F(f,u*a**k.count(3)*b**k.count(6))
    out=[]
    for i in range(4):
        row=[]
        for j,v in enumerate([16,0,0,-3,3,0,0,0]):
            f=rows[i][j]+rows[[0,3,2,1][i]][[0,2,1,3,4,5,7,6][j]].swap()
            if v:f=f+F(v*B[i].n,B[i].d)
            print(i,j,len(f.n),hs.f.factor(str(f.d).replace('^','**')),flush=True)
            row.append(f)
        out.append(row)
    return out
if __name__=='__main__':
    out=calc()
    data=[[f.data() for f in r] for r in out]
    (ROOT/'data/v20ab_hspin.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
