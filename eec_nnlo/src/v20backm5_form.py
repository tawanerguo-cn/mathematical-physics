"""The u2 -> infinity, v2 -> 0 ray. Integrate out the recoil and outer loop node."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5_source import lanes,path,read,write,results,colors,usage,Q,P
from v20rvjet_rat import R,b,poch,Series,Mat,reg
from v20rayform import Set,ring,add,pp,deg,reduce1,lru_cache,split,flags,combinations
from collections import Counter,defaultdict
from itertools import permutations
from math import factorial
import sys,time

@lru_cache(None)
def recoil(d,n):
    if d<=0:return R()
    return poch(1-d,1)*poch(-n,-4)*poch(d+n,4)/(factorial(d-1)*poch(1+n,5)*poch(1-d-n,-3))

@lru_cache(None)
def pref(d,n,C,k,o,h,cor):
    t=recoil(d,n)
    if C:t+=recoil(d-1,n)-recoil(d,n-1)
    t*=poch(k,-1)*factorial(max(0,o-1))/(2*(1+b))
    if cor:t*=h-2*b
    # Remove all possible Laurent poles here. Each subsequent integration
    # can consume one further power of b, at most 5 altogether.
    t*=b**3
    assert t.val()>=0
    if not t:return P([])
    return P((Series(t.u.coeffs(),prec=9)/Series(t.v.coeffs(),prec=9)).coeffs())

def emit(E,A,row):
    c,l,m,k,d,x,y,p,o,*z=row
    w=Q(z.pop());mu=tuple(z)
    i,j=-E.count(13),-E.count(11)
    h=2*k+o-len(A)-sum(mu)
    def term(f=1,n=0,C=0,dx=0,dy=0,di=0,dj=0,g=k,s=o,v=mu,cor=False):
        if not f:return
        r=1-d-n+C
        key=c,n,x+dx+r-1,y+dy+r-1,i+di+n-3,j+dj,-s,-g,2*g+s-len(A)-sum(v),*v
        z=pref(d,n,C,g,s,h if cor else 0,cor)
        if z and l<=8:
            yield key,z.left_shift(l)*(w*f)
    yield from term(n=m)
    if m==0:return
    yield from term(p-E.count(12)-E.count(14),C=1,dx=-1)
    yield from term(-E.count(7)-E.count(14))
    yield from term(-E.count(13),dy=1,di=-1)
    yield from term(-3-E.count(13),C=1,di=-1)
    yield from term(-3,di=-1,dj=1)
    if o:
        yield from term(g=k-1,s=o+1,cor=True)
        for r,t in enumerate(A):
            a=list(mu);a[r]+=1
            v=tuple(a)
            if not t&8:yield from term(-1,C=1,s=o+1,v=v)
            u=11^t
            if u in (3,9,10,11):
                yield from term(-1,dx=int(u==10),dy=int(u==9),dj=int(u==11),s=o+1,v=v)

def groups():
    G=defaultdict(list)
    for r,(_,_,_,_,E,A,B,rev) in enumerate(lanes()):
        G[A,bool(B)].append((r,E))
    return sorted(G.items())

def form(ix,stop=-4,by_family=False):
    (A,outer),rays=groups()[ix]
    T=defaultdict(P);Z=defaultdict(Q)
    for r,E in rays:
        doc=read(path(r))
        for row in doc['data']:
            c,l,m,k,d,a,q,p,s,*z=row
            if m==-1:
                w=Q(z.pop())
                Z[c,l,k,d,a,q,E.count(13),E.count(11),s,*z]+=w
            for key,q in emit(E,A,row):
                if by_family:
                    if key[1]:continue
                    key=((doc['lane'][0],c),*key[1:])
                    if outer and A in ((0,1,3,11),(0,8,10,11)) and key[5]:
                        assert key[5]==1
                        for j in (3,4):
                            h=list(key);h[5]=0;h[j]+=1
                            T[tuple(h)]+=q
                        continue
                T[key]+=q
    assert not any(Z.values())
    prec=len(A)+5+stop
    assert 0<prec<=9
    return {k:v.truncate(prec)for k,v in T.items()if v.truncate(prec)}

def geo(A,outer,fix,straight=False):
    a,q,*v=ring().gens();g=ring().constant(1)
    B=1+a;W=B+q
    alpha=v[:len(A)-1]
    alpha.insert(fix,g)
    H=sum(alpha)
    X={3:g,9:q,10:a,11:W}
    F=sum((alpha[i]*alpha[j]*X.get(A[i]^A[j],0)for i,j in combinations(range(len(A)),2)),0*g)
    L=sum((alpha[i]*((not t&1)+a*int(not t&8))for i,t in enumerate(A)),0*g)if outer else g
    if not straight and A in ((0,1,3,11),(0,8,10,11)):
        if outer:W=g # The separate W exponent vanishes in these groups.
        else:
            # q -> (1+a)q. The Jacobian is added by table().
            F=F.compose(a,B*q,*v)
            W=B*(1+q)
            q=B*q
    factors=(a,q,B,W,L,F,H,*alpha)
    slopes=(-3,-3,0,0,0,1,-2,*(0 for t in A))
    D={}
    for p,b0 in zip(factors,slopes):
        assert p
        add(D,p,Mat([[b0]]))
    return D,factors

def options(A,outer):
    d=len(A)+1
    V=[]
    for f in range(len(A)):
        D,z=geo(A,outer,f)
        base=frozenset(k for k in D if len(k)>1)
        for order in permutations(range(d)):
            G=base;t=[];bad=0
            for i,j in enumerate(order):
                if any(deg(k)[j]>1 for k in G):break
                rt=[split(k,j)for k in G if deg(k)[j]]
                if not rt:break
                if any(c!=1 for l in flags(rt,order[i+1:]) for _,c in l):break
                bad+=sum(any(c<0 for _,c in k)for k in G if deg(k)[j])
                t.append(len(rt));G=reduce1(G,j)
            else:
                V.append((bad,sum(t),tuple(t),f,order))
    return sorted(V)

def table(T,D,factors):
    x=Set(D)
    rows=tuple(x.product([(u,1)])for u in factors)
    assert all(c==1 for c,v in rows)
    tab=defaultdict(lambda:defaultdict(P))
    for (c,n,*e),w in T.items():
        if factors[3]==1:assert not e[3]
        if len(factors[1])>1:e[2]+=1
        v=tuple(sum(i*j for i,j in zip(u,e))for u in zip(*(v for _,v in rows)))
        tab[c,n][v]+=w
    return {k:{v:w for v,w in u.items()if w} for k,u in tab.items()}

def report(idx):
    from v20rayaudit import audit
    for ix,(key,rays)in enumerate(groups()):
        if ix not in idx:continue
        V=options(*key)
        if not V:
            print(ix,key,len(rays),'-',flush=True)
            continue
        T=form(ix)
        bad,_,t,f,o=V[0]
        D,F=geo(*key,f)
        J=table(T,D,F)
        tot=set().union(*(j.keys() for j in J.values()))
        Q=audit(D,tot,list(o),False)if tot else []
        print(ix,key,len(rays),len(V),V[0],len(T),len(tot),len(Q),[(v,a,b)for v,a,b in Q if a==0 and b<=0],flush=True)
if __name__=='__main__':
    report(range(*map(int,sys.argv[1:]))if len(sys.argv)>1 else range(1000))
