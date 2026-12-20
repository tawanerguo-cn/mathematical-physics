# SPDX-License-Identifier: GPL-3.0-or-later
"""Symbolic scalarization of MCFM fpp/fpm in the conventions of singlet_rv.
Uses the existing checked input reader. All polynomial operations are exact.
Local order (q, Qbar, Q, qbar), invariants ordered 12,13,14,23,24,34.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq
from singlet_rv import primitive,source

OUT=Path(__file__).resolve().parents[1]/'results'
inverses={}
def tidy(d):return {k:v for k,v in d.items() if v}
def obj(a):
    if isinstance(a,Spin):return a
    return Spin({():Fraction(a)})
def var(a):return Spin({(a,):Fraction(1)})

def bar(t):
    if t[0] in 'ab':
        return ('b' if t[0]=='a' else 'a')+t[1:]
    return t

class Spin:
    def __init__(self,d):
        self.d=tidy(d)
    def __add__(self,b):
        r=self.d.copy()
        for k,v in obj(b).d.items():r[k]=r.get(k,0)+v
        return Spin(r)
    __radd__=__add__
    def __neg__(self):return Spin({k:-v for k,v in self.d.items()})
    def __sub__(self,b):return self+(-obj(b))
    def __rsub__(self,b):return obj(b)+(-self)
    def __mul__(self,b):
        r=defaultdict(int)
        for k,v in self.d.items():
            for j,w in obj(b).d.items():r[tuple(sorted(k+j))]+=v*w
        return Spin(r)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        out=obj(1)
        for _ in range(n):out=out*self
        return out
    def __truediv__(self,b):return self*obj(b).inv()
    def __rtruediv__(self,b):return obj(b)*self.inv()
    def conj(self):
        return Spin({tuple(sorted(map(bar,k))):v*(-1)**sum(t[0] in 'ab' for t in k) for k,v in self.d.items()})
    def key(self):return tuple(sorted(self.d.items()))
    def inv(self):
        if self.key() in inverses:return inverses[self.key()]
        if len(self.d)!=1:raise ValueError(self.key())
        (tokens,c),=self.d.items()
        out=obj(1/c)
        for h in tokens:
            if h[0] in 'ab':out=out*(-var(bar(h))*var('/s'+h[1:]))
            else:out=out*var('/'+h)
        return out
    def arg(self):
        ((h,),c),=self.d.items()
        assert abs(c)==1 and h[0] in 'st'
        return h

def named(m,i,j):
    if i==j:return obj(0)
    if i>j:return (-1 if m in 'ab' else 1)*named(m,j,i)
    return var(m+str(i)+str(j))

def charge(order,parity=False):
    order=[0]+list(order)
    return tuple({(i,j):named(m,order[i],order[j]) for i,j in product(range(1,7),repeat=2)}
                 for m in ('bas' if parity else 'abs'))

def setup():
    a,b,s=charge(range(1,7))
    for i,j in permutations(range(1,5),2):
        x=sum(a[i,k]*b[k,j] for k in range(1,5) if k not in [i,j])
        for y in (x,-x):
            for n in (1,2):
                inverses[(y**n).key()]=y.conj()**n*var('/h%d%d'%(min(i,j),max(i,j)))**n
    x,y,z=s[1,2],s[3,4],s[5,6]
    gram=x*x+y*y+z*z-2*x*y-2*x*z-2*y*z
    inverses[gram.key()]=var('/D')
    return a,b,s

def loop(name):
    def f(*args):return var('@'+name+':'+','.join(v.arg() for v in args))
    return f

def expand():
    a,b,s=setup()
    t=lambda *args:var('t'+str(next(iter(set(range(1,5)).difference(args)))))
    env0=dict(za=a,zb=b,s=s,t=t)
    for name in ['l0','l1','lnrat','lsm1','i3m','lsm1_2mh','lsm1_2mht']:env0[name]=loop(name)
    out=obj(0)
    for st in ['pp','pm']:
        env=env0.copy()
        for v,code in source(st):env[v]=eval(code,{'__builtins__':{}},env)
        idx=(3,4,1,2,6,5) if st=='pp' else (3,4,1,2,5,6)
        partner=charge(idx,st=='pp')
        # Keep tree 3-particle masses as named denominator factors.
        i,j=(2,3) if st=='pp' else (3,2)
        za,zb,s=partner
        tree=(zb[1,i]*za[5,4]*(za[j,1]*zb[1,6]+za[j,i]*zb[i,6])/t(*idx[:3])
              +za[j,4]*zb[6,1]*(za[5,j]*zb[j,i]+za[5,4]*zb[4,i])/t(*idx[1:4]))/(s[2,3]*s[5,6])
        if i==3:tree=-tree
        print(st,'loop',len(env['t0'].d))
        out+=env['t0']*tree.conj()
    return out
pairlist=[i+j for i,j in combinations('1234',2)]
edges=pairlist+['56']+[i+j for i in '1234' for j in '56']
sctx=fmpq_mpoly_ctx.get(['s'+i for i in edges])
pctx=fmpq_mpoly_ctx.get(['s'+i for i in pairlist])
def lookup(ctx):
    return {k:v for p,v in zip(edges,ctx.gens()) for k in (p,p[::-1])}
sr=lookup(sctx)
sp=lookup(pctx)
S=sum(pctx.gens())
X={i:sum(sp[i+j] for j in '1234' if j!=i) for i in '1234'}
factors={'s'+e:sp[e] for e in pairlist}
factors['s56']=S
factors.update({'t'+i:S-X[i] for i in '1234'})
factors.update({'h'+i+j:X[i]*X[j]-S*sp[i+j] for i,j in pairlist})
factors['D']=(S-sp['12']-sp['34'])**2-4*sp['12']*sp['34']

@lru_cache(None)
def powered(k,n):
    return factors[k]**n

@lru_cache(None)
def word(a,b):
    if not a:return '',1
    def dfs(path,left,right):
        if not left:return (path[:-1],1) if path[-1]==path[0] and not right else None
        i=path[-1]
        for k,e in enumerate(left):
            if k and e==left[k-1]:continue
            if i not in e:continue
            r=dfs(path+e.replace(i,''),right,left[:k]+left[k+1:])
            if r is not None:return r[0],r[1]*(1 if e[0]==i else -1)
    return dfs(a[0],b,a[1:])

def canonical(w):
    if len(w)<4:return ''.join(sorted(w))
    return min(t[i:]+t[:i] for t in (w,w[::-1]) for i in range(len(t)))

@lru_cache(maxsize=20000)
def tr(w):
    if not w:return sctx.constant(2)
    if len(w)==2:return sr.get(w,sctx.constant(0))
    for i in range(len(w)):
        if w[i]==w[i-1]:return sctx.constant(0)
    for i in range(len(w)):
        if w[i]==w[i-2]:
            r=w[i:]+w[:i]
            return sr[r[-2:]]*tr(canonical(r[:-2]))
    return sum((1 if j%2 else -1)*sr[w[0]+w[j]]*tr(canonical(w[1:j]+w[j+1:]))
               for j in range(1,len(w)) if w[0]!=w[j])/2

@lru_cache(None)
def project(monom):
    q=monom[:6]
    k=pctx.from_dict({q:1})*S**monom[6]
    side=[edge for edge,n in zip(edges[7:],monom[7:]) for _ in range(n)]
    assert len(side)<=3
    vec=[-X[e[0]] for e in side]
    av=pctx.constant(1)
    for x in vec:av*=x
    for i,j in combinations(range(len(side)),2):
        sigma=1 if side[i][1]==side[j][1] else -1
        v=vec[i]*vec[j]-2*S*sp.get(side[i][0]+side[j][0],0)
        if len(side)==3:v*=vec[3-i-j]
        av+=sigma*v/3
    return 6*k*av/(2**len(side))

@lru_cache(None)
def trace(a,b):
    common=Counter(a)&Counter(b)
    aa=tuple(sorted((Counter(a)-common).elements()))
    bb=tuple(sorted((Counter(b)-common).elements()))
    w,sign=word(aa,bb)
    # A scalar 1 has real part 1, while tr(1)/2=2.
    v=sign*tr(canonical(w)) if w else sctx.constant(1)
    for e,n in common.items():v*=(-sr[e])**n
    return sum(c*project(monom) for monom,c in v.to_dict().items())

def group(v):
    polys={}
    for k,c in v.d.items():
        a,b=(tuple(x[1:] for x in k if x[0]==sign) for sign in 'ab')
        d=Counter(x[1:] for x in k if x[0]=='/')
        (name,)=tuple(x[1:] for x in k if x[0]=='@')
        h=trace(a,b)*fmpq(c.numerator,c.denominator)
        for tok in k:
            if tok[0] not in '@/ab':h*=factors[tok]
        if name=='i3m:s34,s12,s56':name='i3m:s12,s34,s56'
        name=(name, bool(d["D"]))
        if name not in polys:polys[name]=(h,d)
        else:polys[name]=plus(polys[name],(h,d))
    return {name:reduce(*pair) for name,pair in polys.items()}

def mul(p,c):
    for name,n in c.items():p=p*powered(name,n)
    return p

def plus(u,v):
    p,a=u;q,b=v
    z=a|b
    return mul(p,z-a)+mul(q,z-b),z

def reduce(p,d):
    for k in list(d):
        while d[k]:
            q,r=divmod(p,factors[k])
            if r:break
            p=q
            d[k]-=1
    return p,+d

@lru_cache(None)
def table():
    f=group(expand())
    I,d=f.pop(('i3m:s12,s34,s56',True))
    A,p=f.pop(('lnrat:s12,s56',True))
    B,q=f.pop(('lnrat:s34,s56',True))
    a,b=sp['12'],sp['34']
    out={k:v for (k,uses),v in f.items() if not uses}
    assert len(out)==len(f)
    for key,(r1,r2) in zip('XYZ',[(b,b-S),(a-S,a),(-b,-a)]):
        v,u=reduce(*plus(plus((-I,d),(r1*A,p)),(r2*B,q)))
        assert 'D' not in u
        out['m'+key+':s12,s34,s56']=v,u
    return out

def save():
    rows=[]
    for key,(p,d) in table().items():
        rows.append(dict(label=key,den=dict(d),num=[list(map(int,m))+[int(c.p),int(c.q)] for m,c in p.to_dict().items()]))
        print(key,len(p),p.total_degree(),dict(d))
    data=dict(order='q Qbar Q qbar',variables=pairlist,normalization='single ordered F_f T_h^*, six lepton directions, no 1/64',rows=rows)
    (OUT/'s4v3_scalar.json').write_text(json.dumps(data,separators=(',',':'))+'\n')

if __name__=='__main__':save()
