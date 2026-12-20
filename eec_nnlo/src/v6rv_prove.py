"""Exact spin-dependent and spin-independent collinear limits of the full v5 B kernel.
Run from the project root with the v5d4 kernels built and src on PYTHONPATH.
"""
import hashlib, re
import sympy as s
from v5d4_build import source, parse, statements, assign
from pathlib import Path
a,b,c,d,e,f,u,v,x,y,F,U,V=s.symbols('a b c d e f u v x y F U V')
X,Y,R,S=s.symbols('X Y R S') # X=ln x,Y=ln y,R=ln 1-x, S=ln 1-y
L,M,I,J,P,Q=s.symbols('L M I J P Q') # L=li(1-u), M=li(1-v), I=li(x),J=li(y),P=li(1-x),Q=li(1-y)
names=['s12','s13','s14','s23','s24','s34','s134','s234','s1234']
loc=dict(zip(names,[a,b,c,d,e,f,u,v,s.Integer(1)]))
loc['logl']=lambda h:{1/c:-R-U,1/d:-Y-V,u/f:U-F,v/f:V-F,1/f:-F,1/u:-U,1/v:-V}[h]
lc1u,lc1v=-U/(1-u),-V/(1-v)
lc2u,lc2v=(1-u*lc1u)/(1-u),(1-v*lc1v)/(1-v)
ld0_143,ld0_234=I+R*(F-U),Q+Y*(F-V)
ld0_1423=M-Q+(V-Y)*(U+R)/2
ld0_2314=L-I+(U-R)*(V+Y)/2
loc.update(lc1_134=(U-F)/u,lc1_1234=lc1v,lc1_234=(V-F)/v,lc1_2134=lc1u,
 lc2_134=1/u,lc2_234=1/v,lc2_1234=lc2v,lc2_2134=lc2u,
 lcd1_1342=lc1u/v,lcd1_2341=lc1v/u,lcd2_1342=lc2u/v,lcd2_2341=lc2v/u,
 ld0_143=ld0_143,ld0_234=ld0_234,ld0_1423=ld0_1423,ld0_2314=ld0_2314,
 ld1_234=ld0_234/e,le1_1432=(ld0_143+ld0_2314-ld0_234-ld0_1423)/(u*v))
terms=[]
src=Path('build/v5d4/uc12.inc').read_bytes()
assert hashlib.sha256(src).hexdigest()=='52f662ab0a92259631ef99a463d6141616b34b6cc05fb9a9446f17c3eb239ee3'
rows=src.decode().splitlines()
assert len(rows)==53 and all(h.count('(1/(s34*s34))')==1 for h in rows)
for h in rows:
  h=h[10:-1].replace('(1/(s34*s34))','1')
  for var in re.findall(r'l[a-z]+\d+_\d+',h):loc.setdefault(var,s.Symbol(var))
  j=eval(h,{'__builtins__':{}},loc).xreplace({f:0}).xreplace({a:1-u-v,b:u*x,c:u*(1-x),d:v*y,e:v*(1-y)})
  if j!=0:terms.append(j)
assert len(terms)==29
g=s.Add(*terms)
m1={x:1-x,y:1-y,X:R,Y:S,R:X,S:Y,I:P,J:Q,P:I,Q:J}
m2={u:v,v:u,x:y,y:x,U:V,V:U,X:Y,Y:X,R:S,S:R,I:J,J:I,P:Q,Q:P,L:M,M:L}
g=g+g.xreplace(m1)
g=g+g.xreplace(m2)
p=s.Poly(g,F,U,V,L,M,I,J,P,Q,X,Y,R,S)
spin=(3+X+Y+R+S)*F+2*U*V-U*(X+R)-V*(Y+S)+2*(L+M)-S*X-R*Y+6-(u+v)/2
assert all(s.cancel(k)==0 for k in (p-s.Poly(64*spin*(x-y)**2,*p.gens)).coeffs())
print('uc12 leading coefficient at arbitrary x,y passed',flush=True)

# Rational terms read directly from the pinned Fortran source, including the v5 typo correction.
trees=dict(zip(names,[a,b,c,d,e,f,u,v,s.Integer(1)]),wt=0,lnf=0)
for h in assign(statements(source('core/ants'),'b40'),'wt'):
    trees['wt']=parse(h,trees)
B=parse(assign(statements(source('core/ants'),'b40'),'b40')[-1],trees)
body=assign(statements(source('Zqq/virtZQ'),'lnf'),'lnf')
assert sum(h.count('7**s12') for h in body)==1
for h in body:
    trees['lnf']=parse(h.replace('7**s12','7*s12'),trees)
H=trees['lnf']/16
H=(H+H.xreplace({b:c,c:b,d:e,e:d}))/2
kin={a:1-u-v+f,b:x*(u-f),c:(1-x)*(u-f),d:y*(v-f),e:(1-y)*(v-f)}
B,H=[s.cancel(f**2*val).xreplace(kin) for val in (B,H)]
assert s.cancel(B.subs(f,0)+2*(x-y)**2)==0
assert s.cancel(H.subs(f,0)+(x-y)**2*(1/(x*(1-y))+1/((1-x)*y))/6)==0
print('LNF, B40 leading coefficients at arbitrary x,y passed',flush=True)

# First subleading power at x=y=t and fixed u,v. C0,D0 are the two independent
# scalar triangle functions on this locus. They are formal generators.
a,b,c,d,e,f,u,v,t,F,U,V=s.symbols('a b c d e f u v t F U V')
X,R=s.symbols('X R') # X=ln t,R=ln 1-t
L,M,I,P=s.symbols('L M I P') # L=li(1-u), M=li(1-v), I=li(t),P=li(1-t)
C0,D0=s.symbols('C0 D0')
r=1-t; A=1-u-v
names=['s12','s13','s14','s23','s24','s34','s134','s234','s1234']
loc=dict(zip(names,[a,b,c,d,e,f,u,v,s.Integer(1)]))
loc['logl']=lambda h:{1/c:-R-U+f/u,1/d:-X-V+f/v,u/f:U-F,v/f:V-F,1/f:-F,1/u:-U,1/v:-V}[h]
lc1u,lc1v=-U/(1-u),-V/(1-v)
lc2u,lc2v=(1-u*lc1u)/(1-u),(1-v*lc1v)/(1-v)
ld0_143=I+R*(F-U)+f*(-r*R/t-1)/u
ld0_234=P+X*(F-V)+f*(-t*X/r-1)/v
ld0_1423=M-P+(V-X)*(U+R)/2+f*(t*X/(r*v)+((U+R)/v-(V-X)/u)/2)
ld0_2314=L-I+(U-R)*(V+X)/2+f*(r*R/(t*u)+((V+X)/u-(U-R)/v)/2)
den=u*v-(u+v+A)*f
c0,d0=r*u,t*v
lam=(1-c0-d0)**2-4*c0*d0
lc1_1423=-(c0*(1-c0+d0)*C0+(1-c0-d0)*(X+V)+2*c0*(U+R))/lam
lc1_2314=-(d0*(1-d0+c0)*C0+(1-c0-d0)*(U+R)+2*d0*(X+V))/lam
ls=(d0*lc1_1423+c0*lc1_2314)/2
q,qn=-1/(A*r),-1/(A*t)
m=1+d0-c0-2*t
l1=q*(ld0_1423+m*C0/2)
l2=qn*(ld0_2314+(1+c0-d0-2*r)*C0/2)
term=q/2*(c0*v*l1+m*ls-c0/2*(U+R)-v*V+d0/2*(X+V))+ls
loc.update(lc1_134=(U-F)/(u-f),lc1_1234=lc1v,lc1_234=(V-F)/(v-f),lc1_2134=lc1u,
 lc2_134=(1-f*(U-F)/u)/(u-f),lc2_234=(1-f*(V-F)/v)/(v-f),lc2_1234=lc2v,lc2_2134=lc2u,
 lcd1_1342=(u*lc1u-f*(V-F)/v)/den,lcd1_2341=(v*lc1v-f*(U-F)/u)/den,lcd2_1342=(u*lc2u-f/v)/den,lcd2_2341=(v*lc2v-f/u)/den,
 ld0_143=ld0_143,ld0_234=ld0_234,ld0_1423=ld0_1423,ld0_2314=ld0_2314,
 ld1_234=ld0_234/e,le1_1432=(ld0_143+ld0_2314-ld0_234-ld0_1423)/den,
 lc0_1423=C0,lc1_314=-R/(u*t),lc1_423=-X/(v*r),lc1_1423=lc1_1423,lc1_2314=lc1_2314,lcd0_1342=(U+V-F)/(u*v),ld1_143=ld0_143/b,ld1_1423=-l1-C0,ld1_2314=-l2-C0,
 ld21_1423=-2/v*term-lc1_1423,ld21_234=0,ld21_432=-(t/r**2*(ld0_234+X)+(F-V)/r)/v,ld22_1423=2/(v*c0)*(1-v)*term+X/(c0*r)+lc1_1423/c0,ld24_1423=2/(v*c0)*(d0-v)*term-v/c0*lc1v+d0/c0*lc1_1423)
gg={a:A+f,b:t*(u-f),c:r*(u-f),d:t*(v-f),e:r*(v-f)}
terms=[]
for h in rows:
  h=h[10:-1].replace('(1/(s34*s34))','1')
  j=eval(h,{'__builtins__':{}},loc)
  if j==0:continue
  j=s.diff(j.xreplace(gg),f).xreplace({f:0})
  if j!=0:terms.append(j)
assert len(terms)==52
g=s.Add(*terms)
m1={t:1-t,X:R,R:X,I:P,P:I,C0:D0}
m2={u:v,v:u,U:V,V:U,L:M,M:L,C0:D0,D0:C0}
g=g+g.xreplace(m1)
g=g+g.xreplace(m2)
gens=F,U,V,L,M,I,P,X,R,C0,D0


from functools import lru_cache
from collections import defaultdict
@lru_cache(None)
def collect(h):
 if not h.has(*gens):return {s.S.One:h}
 if h in gens:return {h:s.S.One}
 if h.is_Add:
  r=defaultdict(list)
  for i in h.args:
   for m,c in collect(i).items():r[m].append(c)
  return {m:s.Add(*v) for m,v in r.items()}
 if h.is_Pow:
  assert h.exp.is_Integer and h.exp>0
  args=[h.base]*int(h.exp)
 else:
  assert h.is_Mul,h
  args=h.args
 p={s.S.One:s.S.One}
 for i in args:
  r=defaultdict(list)
  for x,w in p.items():
   for m,c in collect(i).items():r[x*m].append(w*c)
  p={m:s.Add(*v) for m,v in r.items()}
 return p

def first_power(h):
    return s.factor(s.diff(h.xreplace({x:t,y:t}),f).xreplace({f:0}))
B1,H1=first_power(B),first_power(H)
p=t*r
P2=t**2+r**2
born=(u*u+v*v+2*A)/(u*v)
assert s.cancel(B1-born*P2-4*A*p/(u*v))==0
K=s.Rational
l=R+X
sh=L+M+U*V
L3=(A/(A+u)+A/(A+v)+(A+v)/u+(A+u)/v)/2-born*(sh+K(5,3)*(U+V))
for i,j,o in [(u,v,U),(v,u,V)]:
    L3+=o*(i/(A+j)+(4*A*A+2*A*i+4*A*j+i*j)/(2*(A+j)**2))
# zeta(2) cancels analytically in the sum.
avg=-born/3+P2*(L3+born*(K(11,2)-K(11,12)*(U+V)+X*R-K(3,2)*l+K(40,9)-(l+K(13,6))*(F-(U+V)/2)))
Z=K(19,2)+K(31,9)-K(2,3)*F-K(3,2)*(U+V+l)
amp=spin.xreplace({Y:X,S:R})-1/(3*p)-2*Z
target=avg-amp*(2*A*p/(u*v))
q=collect(g/64+B1*Z+H1-target)
assert len(q)==20
# Rational identity by exact sparse polynomials. Keep a factored denominator
# to avoid expansion of products of many identical Gram denominators.
from flint import fmpq_mpoly_ctx, fmpq
ctx=fmpq_mpoly_ctx.get(("u","v","t"))
vars_map=dict(zip((u,v,t),ctx.gens()))
@lru_cache(None)
def frac(expr):
    if expr.is_Rational:
        return ctx.constant(fmpq(int(expr.p),int(expr.q))),{}
    if expr in vars_map:
        return vars_map[expr],{}
    if expr.is_Pow:
        assert expr.exp.is_Integer
        k=int(expr.exp)
        n,d=frac(expr.base)
        if k<0:
            assert not d and n!=0
            return ctx.constant(1),{expr.base:-k}
        return n**k,{x:y*k for x,y in d.items()}
    assert expr.is_Add or expr.is_Mul,expr
    items=[frac(i) for i in expr.args]
    den={}
    if expr.is_Mul:
        num=ctx.constant(1)
        for n,d in items:
            num=num*n
            for base,k in d.items():
                den[base]=den.get(base,0)+k
    else:
        num=ctx.constant(0)
        for n,d in items:
            for base,k in d.items():
                den[base]=max(den.get(base,0),k)
        for n,d in items:
            for base,k in den.items():
                j=k-d.get(base,0)
                if j:n=n*frac(base)[0]**j
            num=num+n
    return num,den

for monomial,value in q.items():
    num,_=frac(value)
    assert num==0,(monomial,str(num)[:500])
print('full subleading coefficient at x=y=t passed on all',len(q),'formal monomials')
