"""Four two-mass triangles in the FFF, FFA, FAA bare RV cuts."""
from v20rvjet_iweight import *
from v20jrrot_kernel import kernel
from v20rvjet_scalar import get as scalar_rows

COLORS = ("FFF", "FFA", "FAA")
CHAINS = ((0,1,7), (0,3,7), (0,1,7,15), (0,3,7,15))
TARGET = results / "v20jrrot.json"


@lru_cache(None)
def squared(i,k):
    """Lambda^-2. Differentiate H(2+2b,-b) and integrate by parts in lambda."""
    assert (i,k) in ((1,0), (0,1))
    end = {}
    avg = {}
    pole = {}
    for (j,e),(v,w) in hyper(0,1,1).items():
        assert e == 0
        def op(pair):
            return mix(shift(pair[0],c=v),shift(pair[1],c=w))
        end = mix(end,shift(op(g1),times(Rm,-j)))
        avg = mix(avg,op(rational(0,0,j)))
        for n in range(0,k+1):
            pole = mix(pole,shift(op(rational(i+n,1,j)),T,sign(n)*b))
    ans = mix(shift(end,c=i),shift(base(0),c=-k*(2+2*b)/b),
              shift(avg,c=k-i),pole)
    return shift(ans,times(R0,-1),-(3+2*b)/(2+b))


@lru_cache(None)
def loop(M,A,nu,eta):
    """nu in the (0,3,7) chart, i.e. reversed when the original chain begins with 01."""
    c=1+nu[0]-A
    l,m=1+nu[1],1+nu[2]
    h=l+m-A
    if not eta:
        L=lam_scalar(A,l,m)
    elif M[1]==1:
        v=1+sum(eta)
        h-=v
        L=mix(*(shift(rational(l+n-1,A,v)[1],c=sign(n)*comb(m-1,n)) for n in range(m)))
    else:
        assert nu[0]==0
        if eta==(0,):
            L=lam(A,l,m)
        else:
            assert A==0 and eta==(1,)
            L=squared(l-1,m-1)
    g,G=gamma(((A,-1),(c,1),(h,1)),((c+h,2),))
    return g,G,L


@lru_cache(None)
def double_pole(j):
    """Conditional angular moment with f^-2, continuing the recurrence backwards."""
    a,c,*_=slope_i(j)
    a*=b
    c*=b
    m=moment(j,-1)
    V=plus(mm(m,-1+2*b+2*a+2*c),qm(m,-c),qm(ix(0),-2*b-a-c))
    if c:
        V=plus(V,qm(ix(2),c,j=1),qm(m,c,j=2))
    return qm(V,1/(a-1),i=-2)


@lru_cache(None)
def angular(j,f,q):
    assert q>=0 and f>=-2
    if f>=-1:
        return angular1(j,f,q,0)
    return plus(double_pole(j),*(qm(moment(j,n-2),sign(n)*comb(q,n)) for n in range(1,q+1)))


def charts(core,X,Z):
    """Separate the angular factors only. The radial power stays fixed under partial fractions."""
    p,q,f=core
    x,y,r=X
    assert sum(Z)<=1
    if q<0 and f<0:
        assert q==f==-1 and not sum(Z)
        yield (p,0,-1,x,y,r,0,0,-2),False
        yield (p,0,-1,y,x,r,0,0,-2),True
        return
    swap=bool(Z[1] or q<0)
    if swap:
        q,f,x,y,Z=f,q,y,x,(Z[1],Z[0],Z[2])
    assert not Z[1] and q>=0
    yield (p,q,f,x,y,r,Z[0],Z[2],q+f),swap


def families(colors=COLORS):
    return [(c,E,M) for c,E,M,_ in rows() if c in colors and M in CHAINS]


def records(color):
    for c,M,key,pol in scalar_rows((color,)):
        if M not in CHAINS:
            continue
        core,k,X,Z,A,nu,eta=key
        if M[1]==1:
            core,X,Z,nu=core[::-1],X[::-1],Z[::-1],nu[::-1]
        for idx,_ in charts(core,X,Z):
            yield M,A,nu,eta,idx,scalar(pol)


def weights(j,records):
    n,Gn=norm()
    D={}
    for M,A,nu,eta,(p,q,f,x,y,r,z0,z2,t_power),val in records:
        g,G,L=loop(M,A,nu,eta)
        x+=int(j!=2)
        y+=int(j!=1)
        r+=int(j!=0)
        h=z0+z2
        p0=(1+t_power+r,1+p+x+y-h,0,r,-2-r-x-y+h)
        gg=combine(Gn,G)
        pref=n*g*val
        for (i,k,h0,h1,l),a in angular(j,f,q).items():
            aa=pref*a
            for (delta,u),w in L.items():
                e=add(p0,add(delta,(0,0,i,0,0)))+(0,k+x,y,h0,h1,-z0)
                addterm(D,(e,6*l+u,gg),cv(w*aa))
    return {k:v for k,v in D.items() if v.length()}


def reduce_terms(E,D):
    Y=first(E,D)
    A=grouped(1,E,Y)
    return grouped(2,E,A)


def evaluate(D,K):
    out=defaultdict(lambda:s.S.Zero)
    for (p,i,g),v in D.items():
        assert p==()
        for n,r in enumerate(v.coeffs()):
            if not r:
                continue
            assert n>=8-len(K),(i,n,len(K))
            for h in range(8-n):
                out[n+h-6]+=s.Rational(str(r))*sum(reg(g)[l]*K[h-l][i] for l in range(h+1))
    return {k:s.expand(u) for k,u in out.items()}


def cache_path(c,j):
    return results/f"v20jrrot_{c}_{j}.json"


def write_reduced(path,D):
    arr=[(i,g,list(map(str,v.coeffs()))) for (p,i,g),v in sorted(D.items()) if v.length()]
    path.write_text(json.dumps(arr)+"\n",encoding="utf-8")


def read_reduced(path):
    arr=json.loads(path.read_text(encoding="utf-8"))
    return {((),i,tuple(g)):Series([Q(x) for x in v],prec=NQ) for i,g,v in arr}


def run(colors=COLORS,refresh=True):
    start=time.time()
    ans=defaultdict(list)
    for j in (0,2,1):
        E=None
        K=kernel(j)
        for color in colors:
            path=cache_path(color,j)
            if refresh or not path.exists():
                if E is None:
                    E=IEuler(j)
                D=weights(j,records(color))
                print(color,j,summary(D),round(time.time()-start,2),flush=True)
                R=reduce_terms(E,D)
                write_reduced(path,R)
            else:
                R=read_reduced(path)
            V=evaluate(R,K)
            print(color,j,{k:str(u.evalf(12))for k,u in V.items()},round(time.time()-start,2),flush=True)
            ans[color].append(V)
        if E is not None:
            E.clear()
    return {c:merge(*v) for c,v in ans.items()}


if __name__=="__main__":
    refresh="--reuse" not in sys.argv
    colors=tuple(c for c in sys.argv[1:] if c!="--reuse") or COLORS
    assert set(colors)<=set(COLORS)
    out=run(colors,refresh)
    table={"families":families(colors),"A3_RV_b":{c:{k:str(v) for k,v in w.items()} for c,w in out.items()}}
    print(table["A3_RV_b"])
    if colors==COLORS:
        TARGET.write_text(json.dumps(table,indent=2)+"\n",encoding="utf-8")
