"""Exact small-angle constant. Two polynomial GPL integrations and endpoint regularization."""
from si3small import *
def const(M):
    r=x+y;w=1-r
    l=[lv]+[(-1)**(i+1)*(x*y/w)**i/i for i in range(1,4)]
    a=[Q(0)]
    for i in range(3):
        v0=Q(0)
        for c,b in ((x,lt),(y,lu),(x*y,lt+lu)):
            v0+=(1 if c==x*y else -1)*sum((l[j]-(b if j==0 else 0))*(x*y/c)**(i-j)/c for j in range(i+1))
        a.append(x*y*v0/(i+1))
    d=[Q(0)]+[(1-x**i-y**i)/i for i in range(1,5)]
    out=Q(0)
    for i,V in [(0,[1]),(1,l),(3,[lt]),(4,[lu]),(5,a)]:
        for j,D in [(0,[1]),(1,d)]:
            low=-(2+(i==5)+j)
            for e,f in series(M[i][j],low,0).items():
                for b,g in enumerate(V):
                    for h,k in enumerate(D):
                        if e+b+h==0:out+=f*g*k
    V=[1,lv,0,lt,lu,0,Bt+(lt-lv/2)*(Be+ls),Bu+(lu-lv/2)*(Be+ls),(-2*I-lv*(Be+ls))/r]
    D=[1,0,Be-lt-(Be+ls)/2,ls-lu-(Be+ls)/2,(2*I**2-Be-ls)/r]
    h=(out+sum(V[i]*series(M[i][j],0,0)[0]*D[j]
            for i in (0,1,2,3,4,6,7,8) for j in (0,2,3,4) if not (j==0 and i<6)))*x*x*y*y/2
    def cv(p):
        return sum(sp.Rational(str(a))*X**i*(A-X)**j for (i,j,*_),a in p.terms())
    def collect(h):
        d={};out={}
        for m,c in h.p.terms():d.setdefault(m[3:],{})[m[:3]+(0,)*8]=c
        for key,ex in d.items():
            f=Q(R.from_dict(ex),h.q)
            key=''.join(x*k for k,x in zip(key,('v','y','t','u','x','T','U','I')) if k).replace('III','Ir').replace('II','r')
            p=sp.cancel(cv(f.p)/cv(f.q))
            if ('t' in key and 'u' not in key) or 'T' in key or key=='vy' or key=='vyyr' or key=='vyy' or key=='vyr' or key=='Iy' or key=='y':
                p=p.subs(X,A-X)
                key=key.translate(str.maketrans('tuxyTU','utyxUT'))
            k=''.join(sorted(key))
            out[k]=sp.cancel(out.get(k,0)+p)
        return out
    return collect(h)

from fractions import Fraction as F
from collections import Counter
from itertools import product
from functools import lru_cache
def add(*args):
    out=Counter()
    for h in args:out.update(h)
    return {w:q for w,q in out.items() if q}
def scale(c,h):return {w:c*q for w,q in h.items() if c*q}
@lru_cache(None)
def shuf(x,y):
    if not x:return {y:F(1)}
    if not y:return {x:F(1)}
    return add(*({(a[0],)+w:q for w,q in shuf(a[1:],b).items()} for a,b in ((x,y),(y,x))))
def prefix(k,h):return {(k,)+w:q for w,q in h.items()}
def mul(h,g):
    return add(*(scale(q*s,shuf(w,t)) for w,q in h.items() for t,s in g.items()))
def atom(w):return {w:F(1)}
# 2=C=1/R and 3=D=1-1/R in p words. 2 means the letter two in R words.
def dlog(a,b):
    if a==b or a+b==1:return {}
    u,v=sorted((a,b))
    assert v>=2
    d={0:F(-1)}
    if (u,v)==(2,3):d[2]=F(1)
    if (u,v) in ((1,2),(0,3)):d[1]=F(1)
    return d
@lru_cache(None)
def end(w):
    # Regularized G(w;1) as R words. When R->0, any C,D word vanishes.
    if max(w,default=0)<2:return { ((),w):F(1) }
    t=(1,)+w+(0,)
    out=[]
    for i,a in enumerate(w):
        d=add(dlog(a,t[i]),scale(-1,dlog(a,t[i+2])))
        for (h,b),f in end(w[:i]+w[i+1:]).items():
            for e,g in d.items():out.append({((e,)+h,b):f*g})
    return add(*out)
def powers(a,n):
    if n==0:return {0:F(1)}
    if a==0:return {}
    if a==1:return {0:F(1)}
    if a==2:return {-n:F(1)}
    return {-i:F((-1)**i*sp.binomial(n,i)) for i in range(n+1)}
def times(t,h):
    return add(*({(i+j,w,b):c*q for (j,w,b),q in h.items()} for i,c in t.items()))
@lru_cache(None)
def first(i,w):
    if not w:return {(0,(),()):F(1,i+1)}
    a=w[0]
    z={(0,t,b):q for (t,b),q in end(w).items()}
    sub=add(*(times(powers(a,i-j),first(j,w[1:])) for j in range(i+1)))
    return scale(F(1,i+1),add(z,scale(-1,times(powers(a,i+1),z)),scale(-1,sub)))
def g(p=(),r=(),s=1):return {(p,r):F(s)}
def mix(h,k):
    return add(*({(x,y):q*f*i*j for x,i in shuf(p,u).items() for y,j in shuf(r,v).items()}
          for (p,r),q in h.items() for (u,v),f in k.items()))
unit=g()
factor={
 'v':g(r=(1,)),'r':g(r=(0,)),'I':g(r=(0,1),s=-1),
 'x':add(g((0,)),g(r=(0,))),'y':add(g((1,)),g(r=(0,))),
 't':add(g((3,)),g(r=(1,))),'u':g((2,)),
 'U':add(g(r=(0,1)),g((0,2),s=-1),g((1,),(1,)),g((2,),(1,),-1),
         g((1,2),s=-1),g((2,2))),
 'T':add(g(r=(0,1),s=-1),g((1,),(1,),-1),g((1,3),s=-1),g((0,3),s=-1),g((3,3)))}
def factors(key):
    h=unit
    for ch in key:h=mix(h,factor[ch])
    return h
@lru_cache(None)
def zeros(w,n):
    # Coefficients of R^n (log R)^k near the origin.
    if not w:return {0:F(1)} if n==0 else {}
    if w[0]==0:
        h=zeros(w[1:],n)
        if n==0:return {i+1:q/(i+1) for i,q in h.items()}
    else:
        h=add(*(scale(-F(1,w[0]**(n-j)),zeros(w[1:],j)) for j in range(n)))
        if n==0:return {}
    return add(*({j:q*F((-1)**(i-j)*factorial(i),factorial(j)*n**(i-j+1)) for j in range(i+1)} for i,q in h.items()))
@lru_cache(None)
def second(i,w):
    if i==-1:return atom((0,)+w)
    if not w:return {():F(1,i+1)}
    a=w[0]
    h=atom(w)
    if i>=0:
        sub=add(*(scale(a**(i-j),second(j,w[1:])) for j in range(i+1)),scale(a**(i+1),h))
    else:
        h=add(h,{():-zeros(w,-1-i).get(0,F(0))})
        if a==0:sub=second(i,w[1:])
        else:
            n=-1-i
            sub=add(*(scale(-F(1,a**(n+1-j)),second(-j,w[1:])) for j in range(1,n+1)),scale(F(1,a**n),atom(w)))
    return scale(F(1,i+1),add(h,scale(-1,sub)))
@lru_cache(None)
def last(i,den,w):
    if not den:return second(i,w)
    if i>=0:return add(atom((1,)+w),*(second(j,w) for j in range(i)))
    return add(atom((1,)+w),*(scale(-1,second(j,w)) for j in range(i,0)))
def integrate0(D):
    allh=[]
    for key,c in D.items():
        h=[]
        c=sp.cancel(c*A**2*(A-1))
        for (i,j),q in sp.Poly(c,X,A).terms():
            q=F(q)
            for (w,r),f in factors(key).items():
                for (k,t,b),d in first(i,w).items():
                    for v,m in shuf(r,t).items():
                        h.append({(i+j-1+k,v,b):q*f*d*m})
        allh.append(add(*h))
    big=add(*allh)
    out=[]
    for (i,w,b),f in big.items():
        out.append(scale(f,mul(last(i,1,w),atom(b))))
    return add(*out)
Z4=sp.pi**4/90
@lru_cache(None)
def evaluate(w):
    if not w:return sp.Integer(1)
    if sum(w)==0 or all(j==1 for j in w):return sp.Integer(0)
    if w[0]==1 or w[-1]==0:
        k=1 if w[0]==1 else 0
        d=shuf((k,),w[1:] if k else w[:-1])
        return -sum(q*evaluate(v) for v,q in d.items() if v!=w)/d[w]
    return {(0,1):-Z2,(0,0,1):-Z3,(0,1,1):Z3,(0,0,0,1):-Z4,(0,0,1,1):Z4/4,
            (0,1,0,1):3*Z4/4,(0,1,1,1):-Z4,(2,1):Z2/2,(2,1,1):-3*Z3/4,
            (2,2,1):-Z3/8,(2,1,0):-5*Z3/8}[w]
def total(h):
    h=h.copy()
    for a,b in [((0,2,1),(2,0,1))]:
        assert h.get(a)==h.get(b)
        if a in h:
            del h[a];h[2,1,0]-=h.pop(b)
    return sp.expand(sum(q*(-5*Z3/8 if w==(2,1,0) else evaluate(w)) for w,q in h.items()))
def run():
    M=read()
    D=const(M)
    out=integrate0(D)
    t=total(out)
    print('log 0',t,sp.N(t,35),flush=True)
    tests=[]
    for k,h in zip((2,1),logs(M)):
        s=total(integrate0(h))
        r=integrate(h)[0]
        assert sp.simplify(r-s)==0
        print('log',k,s,'checked',flush=True)
        tests.append(str(s))
    data=dict(exact=str(t),decimal=str(sp.N(t,50)),independent_logs=tests,
       integrand={k:str(a) for k,a in D.items()},
       gpl_words=[(w,str(a)) for w,a in sorted(out.items())])
    (ROOT/'results/si3const.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
