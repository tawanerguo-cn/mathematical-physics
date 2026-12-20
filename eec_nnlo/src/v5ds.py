"""General D-channel 34 double-soft coefficient at nondegenerate hard kinematics."""
from pathlib import Path
from collections import Counter,defaultdict
from math import prod
from functools import lru_cache
import json
import cdrq5 as q
from hashlib import sha256
import re
import sympy as s
from fractions import Fraction
from v5ad import statements,read_member
from v5ad_limits import HASHES
ROOT=Path(__file__).resolve().parents[1]
a,x,X,b,y,Y,c,u,z,Z=q.ctx(5).gens()
weights=(0,1,1,0,1,1,0,2,1,1)

def lead(P):
    p=P.to_dict()
    if not p:return 100,q.new()
    W={ex:sum(int(i)*k for i,k in zip(ex,weights)) for ex in p}
    k=min(W.values())
    return k,q.ctx(5).from_dict({ex:v for ex,v in p.items() if W[ex]==k})
@lru_cache(None)
def mass(mask):
    return lead(q.mass(mask))

def B(i,j,w):
    A=i+j
    B=z+Z
    return 2*(w*u*A*B-(i*Z-j*z)**2),[u,u,A,A,B,B]

def cdr():
    rows=defaultdict(q.new)
    for d,p,l,w in q.blocks():
        rows[d]+=(l+1)*4**p*w
    terms=[]
    counts=Counter()
    ds=Counter()
    for d,P in rows.items():
        if not P:continue
        m,R=lead(P)
        m-=sum(mass(i)[0] for i in d)
        counts[m]+=1
        assert m>=-4,m
        if m==-4:
            ds|=Counter(d)
            terms.append((d,R))
    num=sum(R*prod(mass(i)[1] for i in (ds-Counter(d)).elements()) for d,R in terms)
    den=prod(mass(i)[1] for i in ds.elements())*1024
    T=b**2+c**2+2*a*(a+b+c)
    r,p=B(x,X,b)
    t,w=B(y,Y,c)
    R=(r*prod(w)+t*prod(p))*T
    D=prod(p)*prod(w)*b*c*8
    left,right=num*D,den*R
    assert left==right
    return dict(blocks=len(q.blocks()),orders=dict(sorted(counts.items())),
                monomials_before_cross_multiply=[len(num),len(den)],
                monomials_after_cross_multiply=[len(left),len(right)],residual=len(left-right))

class W:
    """Guaranteed P=lambda^k*c+O(lambda^(k+1)), including c=0."""
    def __init__(self,k,c):
        self.k=k
        self.c=s.sympify(c)
    def __add__(self,y):
        b=weight(y)
        if self.k!=b.k:return self if self.k<b.k else b
        return W(self.k,self.c+b.c)
    __radd__=__add__
    def __pos__(self):return self
    def __neg__(self):return W(self.k,-self.c)
    def __sub__(self,y):return self+-weight(y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        b=weight(y)
        return W(self.k+b.k,self.c*b.c)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:assert self.c!=0
        return W(self.k*n,self.c**n)
    def __truediv__(self,y):return self*weight(y)**(-1)
    def __rtruediv__(self,y):return self**(-1)*y

def weight(t):
    return t if isinstance(t,W) else W(0,t)

@lru_cache(None)
def src(file):
    b=read_member('src/'+file)
    assert sha256(b).hexdigest()==HASHES[file]
    return b.decode()

def antenna(name,env):
    lines=statements(src('core/ants.f'),name)
    env=dict(env)
    cls=type(next(iter(env.values())))
    for line in lines[1:-2]:
        if '=' not in line:continue
        key,rhs=line.split('=')
        if rhs.startswith('y('):
            assert key in env
            continue
        rhs=rhs.replace('d0','')
        assert re.fullmatch(r'[0-9a-zA-Z()+*/-]+',rhs)
        assert set(re.findall('[a-zA-Z][0-9a-zA-Z]*',rhs))<=set(env)
        if rhs=='0':env[key]=cls(1000,0)
        else:
            rhs=re.sub(r'(?<![a-zA-Z0-9])([0-9]+)/([0-9]+)(?![0-9])',r'R(\1,\2)',rhs)
            env[key]=eval(rhs,{'__builtins__':{},'R':s.Rational if cls is W else Fraction},env)
    if cls is W:assert not env[name].c.has(s.Float)
    return env[name]

def triple(name,*args):
    keys=statements(src('core/ants.f'),name)[0].split('(')[1].strip(')').split(',')
    assert len(args)==len(keys)==3
    return antenna(name,dict(zip(keys,args)))

def ant_proof():
    a,b,c,x,X,z,Z,u,A,B,L=s.symbols('a b c x X z Z u A B L',positive=True)
    def hard(t):return W(0,t)
    def soft(t):return W(1,t)
    def pair(t):return W(2,t)
    V=hard(b)
    P,Q=soft(x),soft(X)
    U=pair(u)
    J,K=soft(z),soft(Z)
    HK=hard(a)
    T=(b*b+c*c+2*a*(a+b+c))/(b*c)
    env=dict(s13=P,s14=Q,s34=U,s15=V,s35=J,s45=K)
    envB=dict(s12=V,s13=P,s14=Q,s34=U,s23=J,s24=K)
    B0=2*(b*u*(x+X)*(z+Z)-(x*Z-X*z)**2)/(u**2*(x+X)**2*(z+Z)**2)
    out={}
    def test(key,val,order,target):
        assert val.k==order,(key,val.k,order,val.c)
        residue=s.cancel(val.c-target)
        assert residue==0,(key,residue)
        out[key]=[order,0]
    test('E40i',antenna('E40i',env),-4,B0)
    test('B40i',antenna('B40i',envB),-4,B0)
    G=(z*z+Z*Z)/(u*(z+Z)**2)
    test('G30',antenna('G30y5',dict(yau=J,yab=K,yub=U)),-2,G)
    envA=dict(s12=HK,s13=soft(A),s23=soft(B),s14=V,s24=hard(c),s34=soft(L))
    test('A40_left',antenna('A40',envA),-2,T*2*b/(A*L))
    envA.update(s13=V,s14=soft(A),s23=hard(c),s24=soft(B))
    test('A40_right',antenna('A40',envA),-2,T*2*c/(B*L))
    test('sd30_C',triple('sd30y5map',V,soft(A),soft(L)),-2,2*b/(A*L))
    sd=triple('sd30y5map',soft(A),V,soft(L))
    assert sd.k>-2
    out['sd30_D_order_bound']=sd.k
    e=triple('E30y5map',J,K,U)
    q0=triple('Q30y5map',soft(A),V,soft(L))
    assert e.k+q0.k>-4
    out['E30_Q30_order_bound']=e.k+q0.k
    test('A30map',triple('sa30y5map',HK,V,hard(c))+triple('sa30y5map',HK,hard(c),V),0,T/(a+b+c))
    # Both hard, one soft in the A30 B40 counterevent.
    one=dict(s12=HK,s13=P,s14=V,s23=soft(B),s24=hard(c),s34=soft(L))
    aa=antenna('A30y5',dict(yau=V,yub=K,yab=Q))
    eb=antenna('B40',one)
    ei=triple('E30y5map',V,P,soft(L))
    assert aa.k==eb.k==ei.k==-1
    out['A30_B40_order_bound']=aa.k+eb.k
    out['A30_E30_order_bound']=aa.k+ei.k
    return out

def routes():
    single=src('Zqq/aversub0ZQ.f')
    double=src('Zqq/aversub1ZQ.f')
    geo=src('core/kinematics.f')
    assert 'y=yub/(yau+yub)' in geo
    calls=('call pmap5to4(i5,i4,i3,i1,i2,4,3,1,2)',
           'call pmap5to4(i5,i4,i3,i1,i2,3,4,1,2)')
    for term,name in zip(calls,('A14352s','A15432s')):
        block=single.split('function '+name+'(')[1].split('      return')[0]
        assert block.count(term)==1
    block=double.split('function B50ads(')[1].split('      return')[0]
    old='call pmap5to3(i5,i3,i4,i1,i2,1,3,2)'
    new='call pmap5to3(i5,i3,i4,i1,i2,3,1,2)'
    assert block.count(old)==1
    assert block.count('call pmap5to4to3C(i5,i4,i3,i1,i2,3,1,2)')==1
    assert block.count('call pmap5to4to3D(i5,i4,i3,i1,i2,1,3,2)')==1
    assert 'sd30y5map(w12,w23,w13)' in block
    assert 'sd30y5map(w12,w13,w23)' in block
    return dict(original=old,repaired=new)
def proof():
    res=dict(cdr=cdr(),antenna=ant_proof(),routing=routes())
    B1,B2,T,W,G,S1,S2=s.symbols('B15 B25 T W G S1 S2')
    h=T*W*(B1+B2)/8
    s0=G*T*W*(S1+S2)/8
    def average(x,y):return (x+y)/2
    eg=average(4*B1,4*B2)*T*W/16
    it=average(4*S1,4*S2)*G*T*W/16
    assert s.expand(h-s0+it-eg)==0
    res.update(leading_RR=str(h),leading_single=str(s0),leading_EG=str(eg),
               leading_iterated=str(it),leading_residual='0')
    return res
if __name__=='__main__':
    result=proof()
    (ROOT/'results/v5ds.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
