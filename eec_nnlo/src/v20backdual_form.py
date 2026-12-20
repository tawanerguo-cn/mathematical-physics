"""RR double inner gap 12. Eliminate the extra Schwinger variable exactly."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backgap12_gauss import interface,colors,results
from v20rvjet_rat import R,b,Q,P,Series,ctx,poch
from math import comb,prod
from collections import defaultdict
from functools import cache
from itertools import permutations
import json,sys,time
ctx.cap=max(ctx.cap,16)
ctx.threads=1
PAIRS=tuple(permutations((-2,3,-1),2))
def tab(k):
    for name,num,f,U,V,B,a,u,v in interface(k):
        d=defaultdict(P)
        for col,p in num.items():
            for m,q in p.terms():
                h,j,*l,n=map(int,m)
                x=d[col,h+1-a[1],j+1-a[3],l[0]if l else 0]
                x[n]+=q
        yield name,f,a,u,v,d

@cache
def cont(a,c):
    """int dx x^(a+b) (t+(1-t)x)^(c-3b), in 1 and F=b*K(-1,0)."""
    y=defaultdict(R)
    def adv(i,j,dt,d1,h):
        for (l,m,k),q in cont(i,j).items():y[l+dt,m+d1,k]+=q*h
    if c<0:
        z=R(1)/(c+1-3*b)
        adv(a,c+1,-1,0,z*(a+c+2-2*b))
        y[-1,0,0]-=z
    elif a>=0:
        z=R(1)/(a+1-2*b)
        adv(a-1,0,1,-1,-z*(a+b))
        y[0,-1,0]+=z
    elif a< -1:
        z=R(1)/(a+1+b)
        adv(a+1,0,-1,1,-z*(a+2-2*b))
        y[-1,0,0]+=z
    else:y[0,0,1]=1/b
    return {k:q for k,q in y.items()if q}
@cache
def K(L,u,v):
    n=3*u+2*v-L-1
    assert n>=0
    y=defaultdict(R)
    for h in range(n+1):
        for k,q in cont(L-2*u-v-1+h,-v).items():y[k]+=q*((-1)**h*comb(n,h))
    assert all(q.val()>=-1 for q in y.values())
    return {k:q for k,q in y.items()if q}

# An exponent modified by eta=tau*b has slope x+y*tau.
def slopes(tag,a,c):
    z=(0,0);s=a+c
    if tag=='A3_C7':return ((4,-c),(1,c),(2,0),(2,0),(-3,0),z)
    if tag=='A3_C1':return ((1,-s),(1,s),(0,c),(3,a),(-2,0),z)
    if tag=='A1_A6':p,q=0,0
    elif tag=='A1_C7':p,q=0,3
    else:p,q=2,1
    return ((p,s),(q,-s),(1,c),(1,a),z,z)

def terms(tag,a,c,B,u,v,h,j,L):
    """Return t,1-t,w,1-w,1-tw,1-t(1-w) powers, component, multiplier, Beta."""
    _,ar,x,as_,y,p,q=B
    if tag=='A3_C7':
        assert not x and not y and not p
        A=(h,1,a);D=(-h-j+L+v+q,1,-a-c)
        yield (-j+L+v+q-u-1,j-1,2*u+2*v-L-1,L-u-1,-v,0),0,R(1),(A,D)
        return
    if tag=='A3_C1':
        assert not x and not y
        m=L-u
        A=h-u;D=j+m-v;P=m*-1-p;H=-m-q
        yield (-A-D-P-H-1,A+D+P-1,D-1,A-1,-m,0),0,R(1),((m,2,0),(v-m,1,0))
        return
    G=()
    P0=-p;H=-q-v
    d={(0,0,0):R(1)}
    if tag=='A1_A7':d=K(L,u,v)
    elif tag in ('A1_A6','A1_C7'):
        m=L-2*u-v
        G=((m,1,0),(v-m,2,0))
        P0+=m-v
        if tag=='A1_A6':H+=v
        else:H-=u+2*m
    elif tag=='A7_C1':
        P0-=L
        G=((L,0,0),(u+v-L,1,0))
    else:assert tag=='A7'
    for (dt,d1,k),r in d.items():
        yield (h+j+P0-1+dt,-h-j-P0-H+x+y-1+d1,j-1,h-1,-x,-y),k,r,G

def smooth(g):
    """Regular gamma ratio and tau derivative, entries multiplying 1,z2,z3,z2²."""
    h=[(sum(w*x**n for x,y,w in g),sum(w*n*x**(n-1)*y for x,y,w in g))for n in range(2,5)]
    (a,A),(b,B),(c,C)=h
    return ((1,0),(0,0),(Q(a,2),Q(A,2)),(-Q(b,3),-Q(B,3)),
            (Q(c,10)+Q(a*a,8),Q(C,10)+Q(a*A,4)))
def Gs(f,term):
    g=[(f,-2,0,1)]
    if term:
        i,j=term
        g+=[(*i,1),(*j,1),(*tuple(a+b0 for a,b0 in zip(i,j)),-1)]
    return tuple(g)

@cache
def rat(g):
    a=R(1);h=R()
    for m,x,y,z in g:
        if m<=0 and x==0:
            assert not y and z<0,(m,x,y,z)
            return R(),R()
        a*=poch(m,x)**z
        if y:
            sg=1 if m>0 else -1
            for i in (range(1,m)if m>0 else range(m,1)):
                h+=sg*y*z*b/(i+x*b)
    return a,a*h
@cache
def factor(f,G,key):
    g=Gs(f,G)
    a,d=rat(g)
    return a*key,d*key
def convert(v):
    """b² times a rational function as a regular series through b^4."""
    if not v:return Series([],prec=5)
    r=v.val()+2
    assert r>=0,v
    if r>=5:return Series([],prec=5)
    i=next(i for i,x in enumerate(v.v.coeffs())if x)
    a=Series([0]*r+v.u.coeffs()[i+r-2:],prec=5)
    return a/Series(v.v.coeffs()[i:],prec=5)

def build(h,a,c):
    name,f,B,u,v,d=h
    out={};gg=set()
    dim=2 if name=='A1_A7'else 1
    pre={}
    for (col,r,s,l),poly in d.items():
        for p,k,coef,G in terms(name,a,c,B,u,v,r,s,l):
            g=Gs(f,G)
            gg.add(tuple((x,y,z)for m,x,y,z in g))
            key=(G,id(coef))if name=='A1_A7'else (G,0)
            if key not in pre:
                pre[key]=[convert(t*coef)for t in rat(g)]
            for index,y in enumerate(pre[key]):
                if not y.length():continue
                t=p,k+dim*index,col
                val=y*Series(poly.coeffs(),prec=5)
                out[t]=out.get(t,0)+val
    assert len(gg)==1
    return {k:q for k,q in out.items()if q.length()},smooth(gg.pop())
if __name__=='__main__':
    for k in (3,2):
        for h in tab(k):
            if h[0]=='A3_A5':continue
            x,g=build(h,*PAIRS[0])
            print(k,h[0],len(x),min(t.valuation()for t in x.values()),g,usage(),flush=True)
