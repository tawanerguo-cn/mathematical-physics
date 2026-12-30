"""Fibration in t before substituting X=(1-k)/(1-zk).
The printed labels t,k,z correspond to t,X,q in this intermediate ring."""
from v20sing_bt import hats
from v20four_k import unpack
from v20sing_g import *
from v20four_k import parse as parse0
def parse(s):return parse0(s.replace('t','x'))
from v20four_gpl import at_t
from math import factorial

def flip(r):
    def P(w):
        return ring.from_dict({(i[3],i[1],i[2])+(0,)*8:c for i,c in w.terms()})
    return Rat(P(r.num),P(r.den))
X=k; q=z; Y=1+q-X; m=(1-t)*(1-t*q)
jac=(t**5*X**3*Y**2/(2*(X-q))).reduce()
def original(idx):
    return {(b,tuple(w)):(flip(unpack(n,d))*jac*(-8 if idx else 1)).reduce()
        for b,w,n,d in load('bu'+str(idx))}
def termsX(b):
    return {'A':[('1',t*q,1)],'B':[('1',t,1)],'M':[('1',m,1)],
            'Z':[('A',t,1),('B',t*q,1)],
            'C':[('A',(1-t)/(1-t*q),1),('B',(1-t)/(1-t*q),1),('M',q,1)]}.get(b,[])
def connectionX(idx,seed):
    letters={k:flip(r) for k,r in hats[idx].items()}
    stack=list(seed)
    links={}
    for key in stack:
        if key in links:continue
        b,w=key
        edges=[((h,w),d,Q(c,2 if b=='C' else 1))for h,d,c in termsX(b)]
        edges.extend(((b,W),d,Q(c))for W,d,c in diffs(w,letters))
        e=Counter()
        for j,r,c in edges:
            r=r.reduce()
            for F,n in ((r.num,1),(r.den,-1)):
                for f,p in F.factor()[1]:
                    e[j,variable(f)]+=c*int(p)*n
        links[key]=[(j,s,c)for (j,s),c in e.items()if c]
        stack.extend(j for j,s,c in links[key])
    return links
def polycoeff(F,n):
    return ring.from_dict({(0,)+tuple(i[1:]):c for i,c in F.terms()if i[0]==n})
@lru_cache(None)
def abc(h):
    f=parse(h).num
    a,b,c=[Rat(polycoeff(f,j)) for j in (2,1,0)]
    return a,b,c,(b**2-4*a*c).reduce()
def mod2(F,h):
    a,b,c,_=abc(h)
    l=Rat(0);d=Rat(0)
    for i in range(degree(F),-1,-1):
        l,d=(d-l*b/a).reduce(),(Rat(polycoeff(F,i))-l*c/a).reduce()
    return l,d
def pieces(r):
    # Keys (pole, n), if None t^n, for linear f (t-root)^-n
    # for quadratic f n=0: f'/f and n=1: 1/f.
    D=degree(r.num)-degree(r.den)
    prev=[]
    for j in range(D+1):
        w=Rat(polycoeff(r.num,degree(r.num)-j))
        for i,c in enumerate(prev):w-=c*polycoeff(r.den,degree(r.den)-j+i)
        w=(w/Rat(polycoeff(r.den,degree(r.den)))).reduce()
        prev.append(w)
        if w:yield None,D-j,w
    for f,n in r.den.factor()[1]:
        d=degree(f)
        if not d:continue
        h=variable(f)
        if d==2:
            assert n==1
            a,b,c,_=abc(h)
            x,y=mod2(r.num,h)
            p,r0=mod2(r.den//f,h)
            # (p*t+r0)(l*t+v) == x*t+y,  t^2=-(b*t+c)/a
            det=(r0*(a*r0-p*b)+p*p*c).reduce()
            A=((x*r0-p*y)/det/2).reduce()
            B=(((a*r0-p*b)*y+p*c*x)/det-b*A).reduce()
            if A:yield h,0,A
            if B:yield h,1,B
            continue
        assert d==1
        n=int(n);u0=root_t(f)
        den=(r.den//f**n)*f.derivative(0)**n
        sequence=[];F=r.num;H=den
        C=[]
        for j in range(n):
            w=at_t(F,u0)/factorial(j)
            C.append(at_t(H,u0)/factorial(j))
            for i,v0 in enumerate(sequence):w-=v0*C[j-i]
            w=(w/C[0]).reduce()
            if w:yield h,n-j,w
            sequence.append(w)
            F=F.derivative(0);H=H.derivative(0)
def form(h,n):
    if h is None:return t**n
    p=parse(h)
    if degree(p.num)==1:return (t-root_t(p.num))**(-n)
    assert n in (0,1)
    return 1/p if n else Rat(p.num.derivative(0),p.num)
def weight(state):
    b,w=state
    return len(w)+(0 if b=='1'else 2 if b in ('C','Z')else 1)
def split_weights(idx):
    st=time.perf_counter()
    data=original(idx)
    out={}
    for i,(b,r) in enumerate(data.items()):
        A=list(pieces(r))
        test=reduce({b:r-sum(c*form(p,n) for p,n,c in A)})
        assert not test
        out[b]=A
        if not i%10:print(idx,i,len(A),time.perf_counter()-st,flush=True)
    save('bt_parts'+str(idx),[[b,[[p,n,*write_term(u)]for p,n,u in part]]for b,part in out.items()])
    return out
def read_parts(idx):
    return {(i,tuple(w)):[(p,n,unpack(a,d))for p,n,a,d in items] for (i,w),items in load('bt_parts'+str(idx))}
if __name__=='__main__':
    for idx in range(2):
        A=split_weights(idx)
        print('links',sorted(set(s for row in connectionX(idx,A).values()for j,s,c in row)),flush=True)
        print('quadratics',[(k,p,n,len(u.num)) for k,parts in A.items() for p,n,u in parts if p and degree(parse(p).num)>1])


