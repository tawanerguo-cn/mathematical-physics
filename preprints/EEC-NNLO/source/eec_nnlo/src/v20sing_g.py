"""Same-line detector orbit of the singlet matched G_P.
Exact reduction to GPLs of the sphere and the scaling energy t."""
from v20four_gpl import (Rat,Q,ring,one,t,k,z,q,X,Y,x,y,g,m,Z,J,degree,linear,root_t,
        description,split,root,write_term,variable)
from v20four_words import at0
from collections import defaultdict,Counter
from itertools import combinations
from functools import lru_cache
from math import comb
import gzip,json,time

A=(x-g).reduce()
B=(y-g).reduce()
a=(z*Y*(1-y)/(1-z*y)).reduce()
q=q.reduce()
om=(1-q).reduce()
L=(A/m).reduce()
C=(-q/om).reduce()
vletters=[Rat(0),Rat(1),C,(-a/(1-a)).reduce(),(-q/(1-a)).reduce()]
logf=[L,(a/q).reduce()]
def add(d,key,val):
    if not val:return
    if key in d:val=(d[key]+val).reduce()
    d[key]=val
def reduce(d):return {key:v.reduce() for key,v in d.items() if v}
def harmonic(j,p):return sum((Q(1,l**p)for l in range(1,j+1)),Q(0))
def moments(j):
    s=j+1
    return harmonic(j,1)/s,(harmonic(s,2)-harmonic(s,1)/s)/s

def sphere_top():
    # Derive Qbar(u)+R(u)/sqrt(Q2(u)), for the H orientation.
    import sympy as sp
    from singlet_born import numerator
    G,U,V,M,u,v,h=sp.symbols('G U V M u v h')
    b=U*u;d=V*v;c=U-b;e=V-d
    N=numerator(G,b,c,d,e,M)*(V+M)-numerator(G,d,e,b,c,M)*(U+M)
    T,R=sp.div(sp.expand(N),G+b+d,v)
    assert sp.expand(T*(G+b+d)+R-N)==0 and sp.degree(T,v)==1
    T=sp.expand(T.subs(v,u+h*(1-2*u)))
    assert sp.degree(R,u)==3 and sp.degree(T,u)==2
    pref=(J/(2*g*m*(A+m)*(B+m))).reduce()
    def change(B0):
        w=sp.Poly(sp.expand(B0),G,U,V,M,h)
        return (pref*sum(int(c)*g**i*A**j*B**k*m**r*Z**s
                    for (i,j,k,r,s),c in w.terms())).reduce()
    return [change(T.coeff(u,j))for j in range(3)],[change(R.coeff(u,j))for j in range(4)]

def primitive(letters):
    @lru_cache(None)
    def I(p,n,W):
        # Integral from 0 to 1, regularized constant at each boundary.
        if p is not None and n==1:return {(p,)+W:Rat(1)}
        if p is None:
            c=Rat(1)/(n+1)
            out={W:c}
        else:
            r=letters[p]
            c=Rat(1)/(1-n)
            # For high endpoint poles the regular factor W also has a Taylor
            # series. These cases are excluded and checked below.
            assert r.num and r.num!=r.den,(p,n,W)
            out={W:(c*(1-r)**(1-n)).reduce()}
            if not W:add(out,(),(-c*(-r)**(1-n)).reduce())
        def take(a,m,w):
            for key,v in I(a,m,W[1:]).items():add(out,key,(-c*w*v).reduce())
        if W:
            h=W[0];u=letters[h]
            if p is None:
                for j in range(n+1):take(None,j,(u**(n-j)).reduce())
                take(h,1,(u**(n+1)).reduce())
            elif p==h:take(p,n,Rat(1))
            else:
                d=(u-r).reduce()
                take(h,1,d**(1-n))
                for j in range(1,n):take(p,j,-d**(j-n))
        return reduce(out)
    return I

def vwords():
    # [ log(A/m) log(u/(1-u)) + Li2(u)-Li2(1-u) ]
    # label (logs, zeta2-count, word).  u=v*(a+(1-a)v)/(q+(1-q)v)
    du={0:1,3:1,2:-1}
    db={1:1,4:1,2:-1}
    ans=Counter()
    ans[(0,1),0,()]+=1
    ans[(),1,()]-=1
    for i,c in du.items():
        ans[(0,),0,(i,)]+=c
        for j,w in db.items():ans[(),0,(i,j)]-=c*w
    for i,c in db.items():
        ans[(0,),0,(i,)]-=c
        ans[(1,),0,(i,)]+=c
        for j,w in du.items():ans[(),0,(i,j)]+=c*w
    return {k:Q(v) for k,v in ans.items()if v}

def angular():
    poly,rootpart=sphere_top()
    out={}
    for j,w in enumerate(poly):
        l,v=moments(j)
        add(out,((0,),0,()),(w*l).reduce())
        add(out,((),0,()),(w*v).reduce())
    # u=A1 D+A0+Aminus/D.  D=q+(1-q)v.
    pos=((1-a)/om**2).reduce()
    neg=(-q*(a-q)/om**2).reduce()
    zero=(-q*pos-neg/q).reduce()
    Dpow={0:Rat(1)}
    tot={}
    for j,w in enumerate(rootpart):
        for n,f in Dpow.items():add(tot,n-1,(f*w/t).reduce())
        if j<3:
            nxt={}
            for n,f in Dpow.items():
                for d,u in enumerate((neg,zero,pos),-1):add(nxt,n+d,(u*f).reduce())
            Dpow=reduce(nxt)
    pieces={}
    for n,r in tot.items():
        if n<0:add(pieces,(2,-n),(r*om**n).reduce())
        else:
            for j in range(n+1):add(pieces,(None,j),(r*comb(n,j)*om**j*q**(n-j)).reduce())
    I=primitive(vletters)
    for (pole,h),coef in pieces.items():
        for (ls,zz,w),c in vwords().items():
            for word,d in I(pole,h,w).items():add(out,(ls,zz,word),(coef*d*c).reduce())
    return reduce(out)

def diffs(W,letters):
    path=[Rat(1)]+[letters[j]for j in W]+[Rat(0)]
    for i,u in enumerate(W):
        for j,sig in [(i,1),(i+2,-1)]:
            d=(path[i+1]-path[j]).reduce()
            if d:yield W[:i]+W[i+1:],d,sig

def conn_v(key):
    ls,zz,w=key
    for j,i in enumerate(ls):yield (ls[:j]+ls[j+1:],zz,w),logf[i],1
    for u,d,c in diffs(w,vletters):yield (ls,zz,u),d,c

def t_reduce(objs):
    roots={}
    def reg(a):
        u=description(a)
        if u not in roots:roots[u]=a
        return u
    reg(Rat(0));reg(Rat(1))
    def push(r):
        for V,s in [(r.num,1),(r.den,-1)]:
            for f,n in linear(V):
                if degree(f)>0:yield reg(root_t(f)),int(n)*s
    @lru_cache(None)
    def expand(key):
        # Angular value at t=0 times a GPL in t.
        out=Counter({(key,()):1})
        for sub,d,c in conn_v(key):
            for h,s in push(d):
                for (s0,L),w in expand(sub).items():out[s0,(h,)+L]+=s*c*w
        return {k:v for k,v in out.items()if v}
    # After angular integration pole parts must have order <=1 at t=0,1.
    P=defaultdict(dict)
    for state,w in objs.items():
        for pole,n,coef in split(w):
            h=None if pole is None else reg(pole)
            for (s,word),v in expand(state).items():
                add(P[h,n],(s,word),coef*v)
    print('t poles',list(P),'alphabet',list(roots),'n',sum(map(len,P.values())),flush=True)
    I=primitive(roots)
    R={}
    for (p,n),terms in P.items():
        for (state,L),u in terms.items():
            if not u:continue
            for w,c in I(p,n,L).items():
                add(R,(state,w),(u*c).reduce())
    return reduce(R),roots

def save(name,obj):
    with gzip.GzipFile(str(root/'results'/('v20sing_'+name+'.json.gz')),'wb',mtime=0)as f:
        f.write(json.dumps(obj,separators=(',',':')).encode())
def load(name):
    return json.loads(gzip.decompress((root/'results'/('v20sing_'+name+'.json.gz')).read_bytes()))
if __name__=='__main__':
    start=time.monotonic()
    f=angular()
    print('angular',len(f),time.monotonic()-start,flush=True)
    save('angular',[[state,*write_term(r)]for state,r in f.items()])
    d,h=t_reduce(f)
    print('radial',len(d),time.monotonic()-start,flush=True)
    save('t',[[state,*write_term(r)]for state,r in d.items()])
