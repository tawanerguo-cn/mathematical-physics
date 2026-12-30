"""Dirichlet and one-variable integrations on the central f faces."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_center import *
from v20rvjet_rat import b,R,poch,Series
from math import comb
from functools import lru_cache

def kind(ix):
    if ix in (7,8):return 7
    if ix in (21,11):return ix
    assert ix in (6,12,16,17,18,19,20,22)
    return 0

@lru_cache(None)
def ratio(A,B):return poch(A,1)*poch(B,1)/poch(A+B,2)

@lru_cache(20000)
def reduce_loop(ix,k,mu):
    G=centers()[ix][0]
    n=kind(ix);Z=P([1]);T=dict(zip(G,mu))
    A=T[0];r=S=w=0
    if n==11:
        o=1+T[9];d=T[6]
        g=k-o
        a=T[4]+d+1-g;c=T[8]+d+1-g;h=2*k-len(mu)-sum(mu)
        assert d-a-c-h-2+o==A
        core=(a,c,A,a+h+1,h,-o)
        return g,0,d+1,core,R(fac(o-1))
    if n==21:
        o=1+T[13];d=T[2];g=k-o
        core=(d,-o);S=d+1-o
        return g,0,S,core,ratio(1+A+S-g,1+T[12]-g)*fac(o-1)
    inactive=[i for i in G if i&3]
    g=k-sum(1+T[j]for j in inactive)
    C=R(prod(fac(T[j])for j in inactive))
    if n==7:
        o=1+T[5]
        c=T[8]-g
        core=(c,-A-c-2+o,-o)
        return g,0,0,core,C*ratio(T[4]+1-g,A+c+2-o)
    if 4 in T:
        a=1+T[4]-g;c=1+T[8]-g
        C*=ratio(a,c)*fac(A)*poch(a+c,2)/poch(a+c+A+1,2)
    else:
        assert 12 in T
        if 1 in T:S=-(T[1]+1)
        if 2 in T:r=-(T[2]+1)
        C*=ratio(1+A-g,1+T[12]-g+r+S)
    return g,r,S,(),C

@lru_cache(None)
def angular(d,e,f,p,mix):
    # a=D/z, c=E, P=a+c, S=1+z, f=S*P-1.
    if d<0 and e<0:
        return combine((1,0,angular(d+1,e,f,p-1,mix)),(1,0,angular(d,e+1,f,p-1,mix)))
    if (d>0 and e<0):
        return combine((1,0,angular(d-1,e,f,p+1,mix)),(-1,0,angular(d-1,e+1,f,p,mix)))
    if e>0 and d:
        return combine((1,0,angular(d,e-1,f,p+1,mix)),(-1,0,angular(d+1,e-1,f,p,mix)))
    if mix and p<0 and f<0:
        return combine((1,1,angular(d,e,f+0,p+1,mix)),(-1,0,angular(d,e,f+1,p,mix)))
    if mix and p<0 and f>0:
        return combine((1,1,angular(d,e,f-1,p+1,mix)),(-1,0,angular(d,e,f-1,p,mix)))
    if p>0:
        return combine((1,-1,angular(d,e,f+1,p-1,mix)),(1,-1,angular(d,e,f,p-1,mix)))
    return ((d,e,f,p,0,1),)
def combine(*terms):
    w=Counter()
    for c,S,T in terms:
        for d,e,f,p,j,q in T:w[d,e,f,p,j+S]+=q*c
    return tuple((*k,z)for k,z in w.items()if z)

@lru_cache(None)
def conv(ix,g,d,e,f,p):
    # Absorb powers of f into the active chord. With two inactive
    # end lines the active factor is f+S*w*P=(1+w)*f+w.
    n=kind(ix)
    for_mixed=n in (21,11)
    out=[]
    for D,E,F,J,s,q in angular(d,e,f,p,for_mixed):
        if n in(0,7):
            if D>=0 and E>=0 and J==0:continue
            out.append((D,E,0,J,s,g-F,0,0,q))
        elif n==21 or F<=0:
            if F<=0:out.append((D,E,F,J,s,g,0,0,q))
            else:
                for r in range(F+1):
                    out.append((D,E,0,J,s,g-r,F-r,-F,q*(-1)**(F-r)*comb(F,r)))
        else:raise ValueError('mixed numerator')
    return tuple(out)

@lru_cache(None)
def pre(g,G,d,e,f,p):
    # K-h=N-1-2b after the common Gaussian dilation.
    N=G-d-e-f-p
    w=poch(g,-1)/poch(G,-1)*poch(N-1,-2)
    for t in (d,e,f,p):
        if t<0:w/=fac(-t-1)
    return w
@lru_cache(40000)
def regular(ix,k,mu,g,G,d,e,f,p):
    q=reduce_loop(ix,k,mu)[-1]*pre(g,G,d,e,f,p)*b**3
    assert q.val()>=0
    if not q:return P([])
    return P((Series(q.u.coeffs(),prec=10)/Series(q.v.coeffs(),prec=10)).coeffs())
@lru_cache(None)
def mixed(g,d,e,f,p):
    out=[]
    for D,E,F,J,s,q in angular(d,e,f,p,True):
        if F<=0:
            out.append((D,E,F,J,s,g,(0,)*8,q));continue
        for u in range(F+1):
            for j in range(F-u+1):
                a=F-u-j
                r=q*comb(F,u)*comb(F-u,j)*(-1)**j
                if E:
                    out.append((D,E+a,0,J,s+a,g-u,(0,0,a,j,0,0,0,-F),r))
                else:
                    out.append((D+a,E,0,J,s+a,g-u,(0,j,a,0,0,0,-F,0),r*(-1)**a))
    return tuple(out)
def scalar(ix,subset=None):
    K=kind(ix);A=defaultdict(P)
    for (c,n,k,z,d,e,f,p,S,mu),v in expanded(ix):
        if subset and c not in subset:continue
        g,r,s,t,_=reduce_loop(ix,k,mu)
        if ix==11:
            for D,E,F,J,y,G,i,q in mixed(g,d,e,f,p):
                V=addv((*t,0,0),i)
                N=G-D-E-F-J
                key=c,n,z+d,S+s+y-D-E-J-1,V,N,D,E,F,J
                a=regular(ix,k,mu,g,G,D,E,F,J)
                A[key]+=(v*a*q).truncate(10)
            continue
        for D,E,F,J,y,G,w,u,q in conv(ix,g,d,e,f,p+r):
            V=t if K!=21 else(t[0]+w,t[1]+u)
            N=G-D-E-F-J
            key=c,n,z+d,S+s+y-D-E-J-1,V,N,D,E,F,J
            a=regular(ix,k,mu,g,G,D,E,F,J)
            A[key]+=(v*a*q).truncate(10)
    return {k:v for k,v in A.items()if v}
def spath(ix):return results/'v20backr3_scalar'/f'{ix:02}.jsonl.gz'
def save(idx):
    ti=time.perf_counter()
    for ix in idx:
        fp=spath(ix)
        if fp.exists():continue
        A=scalar(ix)
        fp.parent.mkdir(exist_ok=True)
        tmp=fp.with_suffix('.part')
        save_lines(tmp,([*k,list(map(str,v.coeffs()))]for k,v in A.items()))
        tmp.replace(fp)
        print(ix,len(A),Counter(tuple(j for j,q in enumerate(k[-4:])if q<0)for k in A),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
def data(ix):
    with gzip.open(spath(ix),'rt',encoding='utf8')as f:
        for line in f:
            c,n,z,s,t,N,d,e,a,p,v=json.loads(line)
            yield (c,n,z,s,tuple(t),N,d,e,a,p),P(list(map(Q,v)))
if __name__=='__main__':
    save(list(map(int,sys.argv[1:]))or [6,7,8,12,*range(16,23)])
