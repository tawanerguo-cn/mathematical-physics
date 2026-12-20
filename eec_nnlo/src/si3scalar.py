"""Regenerate the exact kappa-stripped gluon spectrum coefficient matrix.
All arithmetic in projectors is over Q(x,y,z); no interpolation."""
from flint import fmpq_mpoly_ctx,fmpq,fmpq_mpoly
from si3cut import bilinear,ROOT,spec_from_file_location,module_from_spec
import json,time
SYMS=['x','y','z','lv','ls','lt','lu','Be','Bt','Bu','I']
R=fmpq_mpoly_ctx.get(SYMS)
one=R.constant(1);zero=R.constant(0)
def poly(x):
    if isinstance(x,fmpq_mpoly):return x
    if isinstance(x,float):
        a,b=x.as_integer_ratio();return R.constant(fmpq(a,b))
    return R.constant(x)
class Q:
    def __init__(self,p,q=one):
        p=poly(p);q=poly(q)
        if q.is_zero():raise ZeroDivisionError
        if p.is_zero():self.p=zero;self.q=one;return
        if not q.is_one():
            d=p.gcd(q);p=p/d;q=q/d
            s=q.leading_coefficient()
            if s!=1:p=p/s;q=q/s
        self.p=p;self.q=q
    def __add__(self,y):
        if isinstance(y,Q):return Q(self.p*y.q+y.p*self.q,self.q*y.q)
        return Q(self.p+poly(y)*self.q,self.q)
    __radd__=__add__
    def __neg__(self):return Q(-self.p,self.q)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if isinstance(y,Q):return Q(self.p*y.p,self.q*y.q)
        return Q(self.p*poly(y),self.q)
    __rmul__=__mul__
    def __truediv__(self,y):
        if isinstance(y,Q):return Q(self.p*y.q,self.q*y.p)
        return Q(self.p,self.q*poly(y))
    def __rtruediv__(self,y):return Q(self.q*poly(y),self.p)
    def __pow__(self,n):return Q(self.p**n,self.q**n)
    def __eq__(self,y):
        if isinstance(y,Q):return self.p==y.p and self.q==y.q
        return self.p==self.q*poly(y)
    def __repr__(self):return '(%s)/(%s)'%(self.p,self.q)
x,y,z,lv,ls,lt,lu,Be,Bt,Bu,I=map(Q,R.gens())
s=x*y*z;v=1-x-y+s;t=1-y;u=1-x
class L:
    @staticmethod
    def log(a):
        for i,r in enumerate((v,s,t,u,1)):
            for j,p in enumerate((v,s,t,u,1)):
                if a==r/p:
                    vec=(lv,ls,lt,lu,0)
                    return vec[i]-vec[j]
        raise ValueError(a)
def hard(s0,t0,v0,w,I0):
    assert s0==s and v0==v and w==1 and I==I0
    assert t0==t or t0==u
    return (Bt if t0==t else Bu)+((s-v-1)/2+v/t0)*I
spec=spec_from_file_location('_si3rat',ROOT/'src/singlet_box.py')
rat=module_from_spec(spec);spec.loader.exec_module(rat)
rat.mp=L;rat.easy=lambda *a:Be;rat.triangle=lambda *a:I;rat.hard=hard
def basis(a):
    assert max(a.q.degrees()[3:])<=0
    parts=[{} for _ in range(9)]
    for m,d in a.p.terms():
        assert sum(m[3:])<=1
        i=0 if not sum(m[3:]) else m.index(1,3)-2
        parts[i][m[:3]+(0,)*8]=d
    return [Q(R.from_dict(p),a.q) for p in parts]
def flatten(M):
    # Integer weights T_ab=diag(1,1,0)+c_a c_b/2
    def proj(f):
        a,b,c=f
        return [a,b,(2*c-a+b)]
    M=[proj(row) for row in M]
    return [basis(x) for col in zip(*M) for x in proj(col)]
def compute():
    kl=[[[bilinear(x,y,z,a,b,rat,o) for b in range(3)] for a in range(3)] for o in (False,True)]
    coeff=[[Q(0) for j in range(5)] for i in range(9)]
    for hel in ['++','+-']:
        A,B=[flatten([[rat.F(k,hel) for k in row] for row in r]) for r in kl]
        for h,(a,b) in enumerate(zip(A,B)):
            g=[b[1],b[5],b[6],b[7],b[8]]
            mul=4*(2 if h%3==2 else 1)*(2 if h//3==2 else 1)
            for i in range(9):
                for j in range(5):
                    if a[i]!=0 and g[j]!=0:coeff[i][j]+=a[i]*g[j]/mul
        print('done',hel,time.time()-start,flush=True)
    return coeff
def write(mat):
    def fix(p):
        return [[int(d.numerator),int(d.denominator),*map(int,m[:3])] for m,d in p.terms()]
    table={}
    for i,row in enumerate(mat):
        for j,y0 in enumerate(row):
            if y0==0:continue
            c,f=y0.q.factor()
            print(i,j,len(list(y0.p.terms())),y0.q.factor())
            table[f'{i},{j}']=[fix(y0.p/c),[[str(g),n] for g,n in f]]
    out={'basis':['1']+SYMS[3:],'disc_basis':['1','dBe','dBt','dBu','dI'],'matrix':table}
    (ROOT/'results/si3matrix.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
    start=time.time()
    write(compute())
