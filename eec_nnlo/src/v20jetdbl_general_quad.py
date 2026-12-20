"""Univariate polynomial terminal reduction with low-degree rational factors."""
from v20jetdbl_general_input import *
from v20jetdbl_general import contract,reduce_words
from collections import defaultdict
X=Poly([0,1])
def sparse_min(T,m):
    """Solve a small polynomial annihilation problem on selected coordinates."""
    n=T[0].nrows();d=T[0].ncols()
    R=Mat([[Z[i,j]for Z in T]for i in range(n)for j in range(0,d,m)])
    B,r=R.rref()
    if r==len(T):return
    for k in range(r+1):
        if k==r or not B[k,k]:
            return Poly([-B[i,k]for i in range(k)]+[1])
def evaluate_poly(p,T):
    R=zero(T[0].nrows(),T[0].ncols())
    for i,c in enumerate(p.coeffs()):
        if c:R+=T[i]*c
    return R
def boundary(Y,Z,T,report=False):
    """Y P0 + Z D on the left. Only the row Krylov space is needed."""
    if iszero(Y)and iszero(Z):return Y
    W=[join(Y,Z)]
    for k in [8,16,24,36,50,80]:
        while len(W)<=k:W.append(W[-1]*T)
        for step in [13,1]:
            p=sparse_min(W,step)
            if p is None:break
            if not iszero(evaluate_poly(p,W)):continue
            r=next(i for i,c in enumerate(p.coeffs())if c)
            g=p.right_shift(r)
            if report:print('endpoint',k,r,g.factor(),flush=True)
            if g.degree()==0:return Y
            d,u,v=(X**(r+1)).xgcd(g)
            assert d==Poly([1])
            D=evaluate_poly((u%g).left_shift(r),W)
            P=W[0]-D*T
            n=Y.nrows()
            return rows(P,range(n))+rows(D,range(n,2*n))
    raise ArithmeticError('large terminal Krylov space')
def powersums(f,k):
    if k<0:return powersums(Poly(f.coeffs()[::-1]),-k)
    a=f.coeffs()[::-1];d=len(a)-1
    C=[Q(d)]
    for i in range(1,k+1):
        C.append(-(sum(C[i-j]*a[j]for j in range(1,min(d,i-1)+1))+(i*a[i]if i<=d else 0))/a[0])
    return C[k]

def parts(F,numer,den):
    """Partial fractions keyed by (factor index, pole order, numerator exponent).
    Negative factor index is the polynomial at infinity."""
    D=prod((f**i for f,i in zip(F,den)),start=Poly([1]))
    num,r=divmod(numer,D)
    T={(-1,0,i):q for i,q in enumerate(num.coeffs())if q}
    if not r:return T
    for j,(f,n)in enumerate(zip(F,den)):
        if n==0:continue
        p=f**n
        g,a,b=(D//p).xgcd(p)
        assert g==Poly([1])
        v=(r*a)%p
        for u in range(n,0,-1):
            v,d=divmod(v,f)
            for i,q in enumerate(d.coeffs()):
                if q:T[j,u,i]=q
    return T
def rational(F,M,A,report=False):
    cap=next(iter(A.values())).nrows();n=M[0].nrows()
    assert F[0]==X and all(f.degree()>0 for f in F)
    s=len(F)
    D=[f.derivative()for f in F]
    def shift(T):return jump(1,cap)*T
    end0=M[0];end1=sum((g*f.degree()for f,g in zip(F,M)),zero(n))
    Work={};Stop={}
    st=time.perf_counter()
    for h,V in A.items():
        P=prod((f**i for f,i in zip(F,h)if i>0),start=Poly([1]))
        for t,q in parts(F,P,[-min(0,i)for i in h]).items():acc(Work,t,V*q)
    if report:print('initial',len(Work),flush=True)
    def card(t):
        f,d,i=t
        return i+1 if f<0 else d-1
    while Work and max(map(card,Work))>0:
        term=max(Work,key=card)
        i,d,k=term
        V=Work.pop(term)
        if iszero(V):continue
        if i<0:
            G=advance_row(shift(V),k+1,end1)
            acc(Stop,(True,k+1,0),G)
            for j,(f,a)in enumerate(zip(F,D)):
                R=(X*a-f*f.degree())*X**k
                if not R:continue
                den=[0]*s;den[j]=1
                B=G*M[j]
                for t,q in parts(F,R,den).items():acc(Work,t,B*(-q))
        else:
            f=F[i];m=1-d
            g,a,_=D[i].xgcd(f);assert g==Poly([1])
            R=(a*X**k)%f
            S=(R*D[i]-X**k)//f
            U=advance_row(V,m,M[i]);G=shift(U)
            if i==0:acc(Stop,(False,-m,0),-G)
            else:acc(Stop,(False,0,0),G*(-R[0]*f[0]**m))
            for j,q in enumerate(S.coeffs()):
                if q:acc(Work,(i,-m,j),V*(-q))
            for j,q in enumerate(R.derivative().coeffs()):
                if q:acc(Work,(i,-m,j),U*(-q))
            for j,z in enumerate(F):
                if j==i:continue
                den=[0]*s;den[j]=1;den[i]=-m
                B=G*M[j]
                for t,q in parts(F,R*D[j],den).items():acc(Work,t,B*(-q))
        if report:print('term',term,'time',round(time.perf_counter()-st,2),flush=True)

    # Frobenius endpoint jets of the shifted rational higher poles.
    E=[zero(cap,n),zero(cap,n)]
    while Stop:
        side,d,r=max(Stop,key=lambda t:(t[1],-t[2]))
        V=Stop.pop((side,d,r))
        T=-end1 if side else end0
        if d==0:
            for _ in range(r):V=V*T
            E[side]+=V
            continue
        G=advance_row(shift(V),d,-T)
        if iszero(G):continue
        acc(Stop,(side,d,r+1),-G)
        for j in range(1,s):
            R=G*M[j]
            for k in range(1,d+1):acc(Stop,(side,d-k,r),R*(-powersums(F[j],k if side else -k)))
    if report:print('endpoint row work',round(time.perf_counter()-st,2),flush=True)
    v=Work.get((0,1,0),zero(cap,n))
    w=sum((Work.get((j,1,f.degree()-1),zero(cap,n))/f.leading_coefficient()for j,f in enumerate(F)),zero(cap,n))
    left=boundary(E[0],v,end0,report)
    right=boundary(E[1],-w,end1,report)
    const=left+right
    head=[];alphabet=[]
    for j,f in enumerate(F):
        T=right*M[j]
        for k in range(f.degree()):
            head.append(Work.get((j,1,k),zero(cap,n))+T*D[j][k]);alphabet.append((j,k))
    return const,head,alphabet

def phase1(mode=0,col=0):
    F,M,C,Z=cached(mode,col);A=raw(mode,col)
    v,t,alpha=rational(F,M,A,True)
    path=root/f'build/v20jetdbl_general_prim{mode}_{col}.gz'
    with gzip.open(path,'wt',encoding='utf8')as out:json.dump(dict(astro=alpha,c=pack(v),head=list(map(pack,t))),out,separators=(',',':'))
    print('head',[(a,sum(1 for row in q.tolist()for t0 in row if t0))for a,q in zip(alpha,t)])
def primitive(mode=0,col=0):
    path=root/f'build/v20jetdbl_general_prim{mode}_{col}.gz'
    with gzip.open(path,'rt',encoding='utf8')as f:d=json.load(f)
    return unpack(d['c']),list(map(unpack,d['head'])),list(map(tuple,d['astro']))

def solve(F,M,C,Z,prim,show=False,details=None):
    const,head,alpha=prim
    L=SimpleNamespace(s=len(M),M=M,n=C.nrows())
    K=const.nrows()-1
    T=contract(L,C,Z,const,Z.N,show,(const,head))
    # Heads have dt/f, tails have dlog(f). Normalize and check unphysical factors.
    U=defaultdict(Q);bad=[]
    for (k,w,z),v in T.items():
        if not w:U[k,w,z]+=v;continue
        i,r=alpha[w[0]]
        u=(i,)+tuple(w[1:])
        if any(F[j].degree()!=1 for j in u):
            bad.append((k,w,z,v));continue
        U[k,u,z]+=v/F[i][1]
    if bad:
        from v20jetdbl_general_gpl import from_terms,rational_letter
        hforms=[rational_letter([0]*r+[1],F[i].coeffs())for i,r in alpha]
        tforms=[rational_letter(f.derivative().coeffs(),f.coeffs())for f in F]
        def letter(w):
            return ((hforms[w[0]],)+tuple(tforms[i]for i in w[1:]))if w else ()
        rows=((k,letter(w),sy.Rational(str(v))*Z.basis[z])for (k,w,z),v in T.items())
        return from_terms(rows,K,True,details)
    rs=[-f[0]/f[1]if f.degree()==1 else str(f)for f in F]
    U={k:v for k,v in U.items()if v}
    return reduce_words(U,rs,Z,K,show,True,details)
def integrate(H,A,C,Z,j=8,show=False,details=None):
    """Return coefficients before normalise for terminal variable gens()[j]."""
    factors=sorted(H)
    forms=[poly(f,j)for f in factors]
    if X not in forms:raise ValueError('The terminal connection must include the ray coordinate')
    keep=[forms.index(X)]+[i for i,f in enumerate(forms)if f!=X and f.degree()>0]
    F=[forms[i]for i in keep]
    M=[H[factors[i]]for i in keep]
    if len(set(map(str,forms)))<len(forms)or any(f.degree()<=0 and f!=Poly([1])for f in forms):
        raise ValueError('Expected distinct nonconstant factors, with spectators gauged to one')
    if keep!=list(range(len(F)))or len(forms)!=len(F):
        tab={}
        for powers,V in A.items():acc(tab,tuple(powers[i]for i in keep),V)
        A=tab
    if not A:raise ValueError('Empty input table')
    prim=rational(F,M,A,show)
    return solve(F,M,C,Z,prim,show,details)
def phase2(mode=0,col=0):
    F,M,C,Z=cached(mode,col)
    report=dict(mode=mode,col=col)
    V=solve(F,M,C,Z,primitive(mode,col),True,report)
    report['raw']=list(map(str,V))
    report['b']={str(k):str(v)for k,v in normalise(V,6).items()if v}
    print(report['b'])
    (results/f'v20jetdbl_general_quad{mode}_{col}.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
    return report

if __name__=='__main__':
    phase1();phase2()

