"""Exact scalarization of singlet qqgg at fixed external momenta.
Auxiliary holomorphic spinors. No division by sampled numbers or fits.
"""
from phase_mom3 import ROOT,ctx,F
from flint import fmpq_mpoly_ctx
from importlib.util import spec_from_file_location,module_from_spec
from collections import defaultdict
import time,json
from functools import lru_cache
spec=spec_from_file_location('_sb3',ROOT/'src/singlet_box.py')
box=module_from_spec(spec);spec.loader.exec_module(box)
R=fmpq_mpoly_ctx.get(('v','a','b','c','d','e','w','t','iv','it'))
v,a,b,c,d,e,w,t,iv,it=R.gens()
unit=R.constant(1);zero=R.constant(0)
factors={'v':v,'a':a,'b':b,'c':c,'d':d,'e':e,'w':w,
         'u':v+b+d,'r':v+a+c,'p':a+b+e,'q':c+d+e,
         'H':(a+c)*(b+d)-v*e,'D':(w-v-e)**2-4*v*e}
class Z:
    def __init__(self,q,inv=None):
        self.val=q if isinstance(q,dict) else {():q if hasattr(q,'terms') else R.constant(q)}
        self.inv=inv
    def __add__(self,y):
        y=wrap(y)
        r=dict(self.val)
        for k,p in y.val.items():r[k]=r.get(k,zero)+p
        return Z({k:p for k,p in r.items() if p})
    __radd__=__add__
    def __neg__(self):return Z({k:-p for k,p in self.val.items()},(lambda:-self.inv()) if self.inv else None)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        y=wrap(y)
        r={}
        for k,p in self.val.items():
            for h,q in y.val.items():
                u=tuple(sorted(k+h))
                r[u]=r.get(u,zero)+p*q
        return Z(r,lambda:self.recip()*y.recip())
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return Z(1)
        return self*self**(n-1) if n>1 else self
    def recip(self):
        if self.inv:return self.inv()
        p=self.scalar()
        if p.is_constant():return Z(unit/p.leading_coefficient())
        return inverse(label(p))
    def scalar(self):
        if not self.val:return zero
        assert list(self.val)==[()],str(self.val)[:72]
        return self.val[()]
    def __truediv__(self,y):return self*wrap(y).recip()
    def __rtruediv__(self,y):return self.recip()*y

def wrap(z):return z if isinstance(z,Z) else Z(z)
def label(p):
    for k,g in factors.items():
        if p==g:return k
    if p==(v-e-w)**2-4*e*w or p==(e-v-w)**2-4*v*w:return 'D'
    raise ValueError(str(p)[:220])
def inverse(tag):return Z({(tag,):unit})
def func(tag):return Z({('$'+tag,):unit})
def ratio(z):
    k=list(z.val);assert len(k)==1 and len(k[0])==1
    return label(z.val[k[0]]),k[0][0]
class Logs:
    @staticmethod
    def log(z):
        m,n=ratio(z)
        return func('ln'+m)-func('ln'+n)
def L0(z):
    m,n=ratio(z)
    return func('L0'+m+n)
def L1(z):
    m,n=ratio(z)
    return func('L1'+m+n)
box.mp=Logs;box.L0=L0;box.L1=L1
box.triangle=lambda *args:func('I')
box.easy=lambda *args:func('E')
box.hard=lambda s,t,v,w,I:func('B'+label(t.scalar()))
def det(u,v):return u[0]*v[1]-u[1]*v[0]
class K(box.K):
    def relabel(self,order,flip=False):
        h=K.__new__(K)
        h.perm=tuple(self.perm[k-1] for k in order)
        A,B=(self.b,self.a) if flip else (self.a,self.b)
        h.a,h.b,h.s=({(i+1,j+1):p[r,s] for i,r in enumerate(order) for j,s in enumerate(order)} for p in (A,B,self.s))
        return h
    def t(self,i,j,k):
        r={self.perm[h-1] for h in (i,j,k)}
        if {5,6}<=r:r=set(range(1,7))-r
        return sum(self.raw[x,y] for x in r for y in r if x<y)
    def h(self,i,r,j):
        q=super().h(i,r,j)
        if {self.perm[i-1],self.perm[j-1]}=={3,4} and type(r)!=int and {self.perm[k-1] for k in r} in ({1,2},{5,6}):
            q.inv=lambda:box.K.h(self,j,r,i)*inverse('H')
        return q

def make(axis):
    l=[(unit,zero),(zero,unit),(unit,unit),(unit,t)]
    r=[(unit,zero),(zero,v),(c*iv,a),(d*iv,b*it)]
    A,B=[tuple(-sum(x[i]*y[j] for x,y in zip(l,r)) for j in (0,1)) for i in (0,1)]
    if axis==0:l.extend([(unit,zero),(zero,unit)]);r.extend([A,B])
    if axis==1:l.extend([(zero,unit),(unit,zero)]);r.extend([B,A])
    if axis==2:
        l.extend([(unit,-unit),(unit,unit)])
        r.extend([tuple((g-h)/2 for g,h in zip(A,B)),tuple((g+h)/2 for g,h in zip(A,B))])
    k=K.__new__(K);k.perm=tuple(range(1,7));k.a={};k.b={};k.s={}
    pair={(1,2):v,(1,3):a,(1,4):b,(2,3):c,(2,4):d,(3,4):e,(5,6):w}
    def bracket(i,j):
        p,q=det(l[i-1],l[j-1]),-det(r[i-1],r[j-1])
        s=pair.get(tuple(sorted([i,j])))
        if s is None:return Z(p),Z(q),Z(-p*q)
        return Z(p,lambda:-Z(q)*inverse(label(s))),Z(q,lambda:-Z(p)*inverse(label(s))),Z(s)
    for i in k.perm:
        for j in k.perm:k.a[i,j],k.b[i,j],k.s[i,j]=bracket(i,j)
    K.raw=k.s
    return k

def spin():
    ks=[make(i) for i in range(3)]
    terms=Z(0)
    # exact polarisation projector on traceless 2x2 matrices
    for hel in ['++','--','+-','-+']:
        f=[box.F(k,hel) for k in ks]
        g=[box.tree(k.relabel(k.perm,True),hel) for k in ks]
        def pol(p):return 2*p[2]-p[0]+p[1]
        terms+=f[0]*g[0]+f[1]*g[1]+pol(f)*pol(g)/2
        print(hel,len(terms.val),sum(map(len,terms.val.values())),flush=True)
    return terms/8

from collections import Counter
from math import prod
C=ctx(4);V,A,B,Cc,D,E=C.gens()
W=V+A+B+Cc+D+E
P={k:g.compose(V,A,B,Cc,D,E,W,V,V,V) for k,g in factors.items()}
@lru_cache(None)
def parity(n):
    if not n:return C.constant(1)
    q=A*D+B*Cc-E*V
    if n==1:return q/2
    return q*parity(n-1)-A*B*Cc*D*parity(n-2)
def simplify(q,den):
    if not q:return q,Counter()
    for k in ['v','a','b','c','d','e','r','u','p','q','H','D','w']:
        while den[k]:
            h,r=divmod(q,P[k])
            if r:break
            q=h;den[k]-=1
    return q,+den
def scalar(q,den):
    # V^(-j), t^(-n) allowed. Pair t with its other root at fixed invariants.
    z=defaultdict(lambda:defaultdict(int));up=down=ne=0
    for (i,a1,b1,c1,d1,e1,w1,r,j,s),h in q.terms():
        i=int(i-j);r=int(r-s)
        up=max(up,r);down=max(down,-r);ne=max(ne,-i)
        z[r,int(w1)][i,int(a1),int(b1),int(c1),int(d1),int(e1)]+=h
    den.update(dict(v=ne,a=up,d=up,b=down,c=down))
    p=C.constant(0)
    for (r,k),coef in z.items():
        m=up-max(0,r);n=down-max(0,-r)
        u=C.from_dict({(i+ne,a1+m,b1+n,c1+n,d1+m,e1):h for (i,a1,b1,c1,d1,e1),h in coef.items() if h})
        p+=u*W**k*parity(abs(r))
    return simplify(p,den)
def reduce_all():
    raw=spin()
    coeff={}
    for key,p in raw.val.items():
        if not p:continue
        tag=key[0][1:] if key and key[0][0]=='$' else 'one'
        den=Counter(x for x in key if x[0]!='$')
        q,h=scalar(p,den)
        if not q:continue
        if tag not in coeff:coeff[tag]=(q,h)
        else:
            w,j=coeff[tag]
            m=h|j
            def rem(v):return prod(P[k]**i for k,i in v.items())
            coeff[tag]=simplify(q*rem(m-h)+w*rem(m-j),m)
    for tag,(q,d) in coeff.items():print(tag,len(q),str(d),flush=True)
    return coeff

def write():
    import gzip
    c=reduce_all()
    out={tag:[[[*map(int,k),int(v.p),int(v.q)] for k,v in q.terms()],dict(d)] for tag,(q,d) in c.items()}
    (ROOT/'results/sbox3.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
def read():
    import gzip
    data=json.loads(gzip.decompress((ROOT/'results/sbox3.json.gz').read_bytes()))
    return {t:(C.from_dict({tuple(r[:6]):F(*r[6:]) for r in p}),Counter(d)) for t,(p,d) in data.items()}

if __name__=='__main__':
    write()
