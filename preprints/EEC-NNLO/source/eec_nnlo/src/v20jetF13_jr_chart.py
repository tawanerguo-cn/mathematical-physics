"""In the z0+z1=1 gauge the two independent transfer coordinates lie in simplexes."""
from v20jetF13_jr import *
from v20tree import Mat
from math import comb
from v20jetF13_direct import project

def mk(i,col,data,key=None):
    S=Star(*(key or jobs0[i]))
    H,T=S.lean(S.expression(col,data))
    x,y,r,s,u,v,t,a,d,c=ring().gens()[:10]
    X=1+x;A=1+a;B=1+d;K=1+r+s
    Z0=[(x,1),(X,-1)]
    Z1=[(X,-1)]
    F=[(r,[(r,1)]),(s,[(s,1)]),(u,[(u,1)]),(1+u,[(1+u,1)])]
    J0={};delta=[];beta=None
    W=K*X+u
    if i in (64,67,76):
        beta=d if i==76 else a
        h=a if i==76 else d
        centre=Z0+[(a,1),(A,-1)]
        F.extend([(x,centre),(beta,centre),(h,Z0+[(A,-1)]),(y,Z1),(x+a+d,Z0),
                  (x+y+a+d,[]),(x+y+a+d+r+s,[(K,1)]),(x+(1+u)*y+a+d+r+s,[(W,1),(X,-1)])])
        JX=r*X*A+x*(1 if i==76 else a)
        JY=JX+(1+u)*A
        J0={fkey((r+a)if i==76 else x+r+a):'L',
            fkey((r+a+y*(1+u))if i==76 else x+r+a+y*(1+u)):'R'}
        fL=[(JX,1),(X,-1),(A,-1)]
        fR=[(JY,1),(X,-1),(A,-1)]
        delta=[(1+u,1),(X,-1)]
        jac=[(x,2),(X,-4),(a,1),(A,-3)]
        ordL=(3,4,7,0,2);ordR=(3,7,0,2,4)
    elif i in (74,86,94):
        if i==94:
            beta=d
            F.extend([(x,Z0),(d,Z0)])
            jac=[(x,1),(X,-4),(B,-2)]
            ordR=(3,0,2,8,4)
        else:
            F.extend([(x,Z0+[(a,1),(A,-1)]),(d,Z0+[(A,-1)])])
            jac=[(x,1),(X,-4),(A,-2),(B,-2)]
            ordR=(3,7,0,2,8,4)
        K6=(1+r*X)*B+u*d;K7=K6*A+x*a*B
        F.extend([(y,Z1+[(d,1),(B,-1)]),(c,Z1+[(B,-1)]),
                  (x+d,Z0),(y+c,Z1),(x+y+c+d,[]),(x+y+d+c+r+s,[(K,1)]),
                  (x+(1+u)*y+d+c+r+s,[(K*X*B+u*d,1),(X,-1),(B,-1)]),
                  ((1+u)*y+r+c,[(K6,1),(X,-1),(B,-1)]),
                  (x+(1+u)*y+r+c,[(K7,1),(X,-1),(A,-1),(B,-1)])])
    elif i==24:
        P=X+r+s
        F=[(u,[(u,1)]),(1+u,[(1+u,1)]),(r,[(r,1),(X,-1)]),
           (s,[(s,1),(X,-1)]),(x,Z0+[(a,1),(A,-1)]),(d,Z0+[(A,-1)]),
           (y,Z1),(x+d,Z0),(x+y+d,[]),(x+y+r+s+d,[(P,1),(X,-1)]),
           (x+(1+u)*y+r+s+d,[(P+u,1),(X,-1)]),
           ((1+u)*y+r,[(1+u+r,1),(X,-1)]),
           ((1+u)*y+r+s+d,[((P+u)*A-x*a,1),(X,-1),(A,-1)])]
        jac=[(x,1),(X,-5),(A,-2)]
        ordR=(7,0,3,2,4)
    else:raise NotImplementedError(i)
    lookup={fkey(f):q for f,q in F}
    if key is not None and key[-1]==():J0={}
    D={}
    for f,M in H.items():
        if f in J0:
            assert not M[0,0]
            continue
        for p,n in lookup[f]:add(D,p,M,n)
    for f,n in jac:add(D,f,Mat([[0]]))
    pos=Set(H).lookup
    def beta_weight(key):
        if beta is None:return 1
        m=key[pos[fkey(beta)]];n=key[pos[fkey(x)]]
        assert min(m,n)>=0
        return factorial(m)/rise(Rat([1+n,2]),m+1)
    for side in (('L','R')if i in (67,76)else('R',)):
        Y=D.copy()
        order=ordL if side=='L'else ordR
        if J0:
            for f,n in (fL if side=='L'else fR)+delta:add(Y,f,Mat([[0]]))
        B0=Set(Y)
        def proc(L):
            v,w=B0.product(L)
            assert v==1
            return w
        terms=[(j,proc(lookup[f]))for j,f in enumerate(Set(H).keys)if f not in J0]
        pre=proc(jac)
        out=defaultdict(Rat)
        for key,q in T.items():
            w=q*beta_weight(key)
            P=list(pre)
            for j,base in terms:
                if key[j]:
                    for k,z in enumerate(base):P[k]+=key[j]*z
            if not J0:
                out[tuple(P)]+=w
                continue
            v={j:key[pos[f]]if f in pos else 0 for f,j in J0.items()}
            assert v['R']==-1 and v['L']>=-1
            def addterm(extra,factor=1):
                out[tuple(i+j for i,j in zip(P,proc(extra)))]+=w*factor
            if v['L']==-1:
                addterm([(f,-n)for f,n in ((fL if side=='L'else fR)+delta)],1 if side=='L'else -1)
            elif side=='R':
                m=v['L']
                for j in range(m+1):
                    addterm([(f,n*(j-1))for f,n in fR]+[(f,n*(m-j))for f,n in delta],comb(m,j)*(-1)**(m-j))
        out={k:a for k,a in out.items()if a}
        if out:yield side,Y,out,order

def calc(D,X,order,show=True,last=False):
    from v20jseven import rank
    from v20jetF13_terminal import reduce_last
    from v20rayform import iszero
    d=len(order)
    N=d+2
    H={c:[(j,k,(),r,0) for k,v in E.items()for j,r in enumerate(v.coeffs())if r and j<=N]for c,E in X.items()}
    dep=rank(H)
    T={c:vectors(v,N)for c,v in X.items()if c not in dep}
    if not T:return {c:{}for c in X}
    Z=mzv(N);C=Z.base
    since=time.monotonic()
    for h,j in enumerate(order):
        if j==0:T={c:project(v,D)for c,v in T.items()}
        L=Stage(D,order[h:])
        ix=Set(D).lookup.get(L.x0)
        drop=ix is None or all(k[ix]>=0 for V in T.values()for k in V)
        if show:print('stage',j,L.n,L.s,[len(v)for v in T.values()],drop,round(time.monotonic()-since,1),flush=True)
        if h==d-1 and last:
            L.out=zero(L.dim,1);L.outconn={f:None for f in D if not deg(f)[j]}
            Y={}
            for c,V in T.items():
                m=reduce_last(V,L,show)
                Y[c]=normalise(close(L,C,Z,m,show=show),d)
            break
        D,C=L.advance(C,Z,drop)
        if any(len(v)*C.nrows()>800000 for v in T.values()):raise OverflowError('sizes')
        T={c:fast(v,L,show)for c,v in T.items()}
    else:
        Y={c:normalise(coefficients(sum(V.values(),zero(N+1,C.nrows())),C,Z,N),d)for c,V in T.items()}
    for c,w in dep.items():
        Y[c]={i:sy.expand(sum((sy.Rational(str(z))*Y[k].get(i,0)for k,z in w.items()),sy.S.Zero))for i in range(-d-1,2)}
    return Y

def raw(i,show=True):
    data=dataset(i)
    I,p,J=jobs0[i]
    rows={c:dict(I=I,edges=p,J=J,id=L[0][-1],count=len(L),method='parent-split',forest=[],audit=[],b=defaultdict(int))for c,L in data.items()}
    parts=defaultdict(dict)
    for c,L in data.items():
        for side,D,A,order in mk(i,c,L):
            au=audit0(D,A,order)
            rows[c]['forest'].append(order);rows[c]['audit'].append(au)
            sig=tuple(sorted((k,int(t[0,0]))for k,t in D.items()))
            parts[order,side,sig][c]=A
    for (order,side,sig),V in parts.items():
        D={k:Mat([[t]])for k,t in sig}
        if show:print('chart',i,side,order,[len(z)for z in V.values()],flush=True)
        U=calc(D,V,order,show,i==24)
        for c,row in U.items():
            for k,z in row.items():rows[c]['b'][str(k)]+=z
    for c,row in rows.items():
        row['b']={i:str(sy.expand(v))for i,v in row['b'].items()if sy.expand(v)}
    emit(i,rows)
    return rows

if __name__=='__main__':
    for k in sys.argv[1:]:
        print(k,flush=True)
        T=raw(int(k))
        print('done',k,{c:r['b'].get('1')for c,r in T.items()},flush=True)
