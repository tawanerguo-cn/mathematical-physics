"""Apply the pair energy derivative D=x1 d1+x3 d3 after reflection 2 <-> 3."""
from v20jetF13_triangle import *
from flint import fmpq_poly as Poly

original=((13,15),(0,1,2),(6,))
denominator=Poly([1,4])*Poly([2,4])*Poly([3,4])
main=((13,15),(0,1,3),(15,))
forest=((13,15,15),(0,1),(10,))
triangles=[(I,(1,3),(10,))for I in ((13,13,15),(13,15,15))]

def lowers(col):
    sums=defaultdict(lambda:defaultdict(Poly))
    for k,X,D,z,idx in cases(col)[original]:
        x=(*X[:2],X[3],X[2])
        d=(D[1],D[0],D[3],D[2],D[4])
        assert d[0]==d[1]==d[3]==-1
        t=2+x[1]+x[3]
        assert t in (1,2,3)
        w=Poly([0]*k+[z])
        for j in (1,2,3):
            if j!=t:w*=Poly([j,4])
        sums[main][x,d]+=w*Poly([5,8])
        for i,branches in ((0,triangles),(3,[forest])):
            a,b=ang[i]
            X1=tuple(n+int(j in (a,b))for j,n in enumerate(x))
            D1=tuple(n+int(j==i)for j,n in enumerate(d))
            for target in branches:
                sums[target][X1,D1]+=w*(1 if i==3 else -1)
    return {key:[(i,X,D,z,idx)for (X,D),v in body.items()
                  for i,z in enumerate(v.coeffs())if z]for key,body in sums.items()}

def solve_forest(c,show=False):
    from v20star import Star
    from v20jetF13_direct import project
    from v20rayaudit import audit
    S=Star(*forest)
    H,T=S.lean(S.expression(c,lowers(c)[forest]))
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    X=1+x;A=1+a
    Q0=[(x,1),(X,-1)]
    Y0=[(X,-1)]
    R=1+r+s
    J=A*(1+u+s*X)+x
    V=R*X+u
    pairs=[
        (d,Q0+[(A,-1)]),(a,Q0+[(a,1),(A,-1)]),(u,[(u,1)]),(u+1,[(u+1,1)]),
        (r,[(r,1)]),(s,[(s,1)]),(y,Y0),(x,Q0+[(a,1),(A,-1)]),
        (y*u+y+s+d,[(J,1),(X,-1),(A,-1)]),(x+a+d,Q0),
        (x+y+a+d,[]),(x+y+r+s+a+d,[(R,1)]),(x+y*u+y+r+s+a+d,[(V,1),(X,-1)])]
    lookup={fkey(f):w for f,w in pairs}
    D={}
    for k,w in H.items():
        for f,n in lookup[k]:add(D,f,w,n)
    B=Set(D)
    seq=[B.product(lookup[k]) for k in Set(H).keys]
    pre=B.product([(x,2),(X,-4),(a,1),(A,-3)])[1]
    assert all(q==1 for q,z in seq)
    A0=defaultdict(Rat)
    pos=Set(H).lookup
    for key,vv in T.items():
        m=key[pos[fkey(a)]];n=key[pos[fkey(x)]]
        assert m>=0 and n>=0
        k=list(pre)
        for l,(_,row)in zip(key,seq):
            if l:
                for j,z in enumerate(row):k[j]+=l*z
        A0[tuple(k)]+=vv*factorial(m)/rise(Rat([1+n,2]),m+1)
    order=(2,7,0,3,4)
    rays=audit(D,A0,order,show)
    assert not any(q for q in rays if not q[1]and q[2]<=0)
    Z=mzv(7);C=Z.base
    A0=vectors(A0,7)
    for k,j in enumerate(order):
        if j==0:A0=project(A0,D)
        L=Stage(D,order[k:])
        i=Set(D).lookup.get(L.x0)
        drop=i is None or all(v[i]>=0 for v in A0)
        if show:print(j,L.n,L.s,len(A0),drop,flush=True)
        D,C=L.advance(C,Z,drop)
        A0=forward(A0,L,show)
    B0=sum(A0.values(),zero(8,C.nrows()))
    Y=normalise(coefficients(B0,C,Z,7),5)
    return {str(i):str(z)for i,z in Y.items()if z}

def solve(c,kind,show=False):
    from v20jetF13_direct import calculate
    path=results/'v20jetF13_energy.json'
    L=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    if kind=='forest':S=solve_forest(c,show)
    elif kind=='triple':S=calculate(main[0],main[2],c,show,lowers(c)[main])
    else:raise ValueError(kind)
    L.setdefault(str(c),{})[kind]=S
    path.write_text(json.dumps(L,indent=1)+'\n',encoding='utf8')
    print(c,kind,S,flush=True)
    return S

if __name__=='__main__':
    import sys
    solve(int(sys.argv[1]),sys.argv[2],True)
