"""FAf 012+0123^k with D02 D12 D13 denominators. Same 4-component core as v20jbeam."""
from v20jbeam import *
from itertools import combinations

# Gaussian arm moments as polynomials in c=(1-u)/(1-t).
def coord(i):
    return [dist(i,1),plus(V(i),times(term(-1),plus(dist(i,1),V(1)))),V(1)]
def product_c(*L):
    out=defaultdict(dict)
    for T in product(*[list(enumerate(l))for l in L]):
        a=sum(j for j,v in T)
        out[a]=plus(out[a],times(*(v for j,v in T)))
    return out

@lru_cache(None)
def arm(D):
    assert D[3]>=-1 and D[0]>=-1 and D[2]>=-1
    labels=[0]*D[1]+[2]*D[4]+[1]*(D[3]+1)
    n=len(labels);assert n<=3
    out=defaultdict(dict)
    def add(m,k,v):out[m,k]=plus(out[m,k],v)
    for count in range(n+1):
        for ids in combinations(range(n),count):
            for k,v in product_c(*(coord(labels[i])for i in ids)).items():add(n-count,k,v)
    for i,j in combinations(range(n),2):
        a,l=labels[i],labels[j]
        dot=[plus(u,v,times(term(-1),dist(a,l)) if p==0 else {})for p,(u,v) in enumerate(zip(coord(a),coord(l)))]
        for k,v in enumerate(dot):add(n-1,k,times(term(one/h),v))
        if n==3:
            for k,v in product_c(dot,coord(labels[3-i-j])).items():add(1,k,times(term(one/h),v))
    return out

def compile3(table=None):
    # Outer labels: group, exponent s, exponent s-w beyond -1, 1-s, w,
    # t, 1-t, Y-t. Removed common 8 Gamma(1-2b) e^(-3 gamma b) / (b^2 Gamma(h)).
    out=defaultdict(zero)
    for (I,p,J),rows in (table if table is not None else data((0,2,3))).items():
        k=I.count(15)
        for j,X,D,val,idx in rows:
            x,y,r,e=X
            for (n,l),terms in arm(D).items():
                m=k-n
                fac=val*b**j*rising(h,n)*[(-one),b,b*(1-b),b*(1-b)*(2-b)][m+1]/h
                # A mask involving leg 3 contributes one extra T=1-s in
                # the numerator before its moving factor is included.
                live=sum(1 for q in J if q&8)
                arg=(idx,1+e-2*n-l,n+l,2+k-e+live,-m,m-1,e-k-n-l-3-J.count(7)-live,2+y)
                for (dx,dy,dr,a,c,v),w in terms.items():
                    key=(arg,x+2+dx,dy,r+1+dr,0,-J.count(5),0,a+D[0],c+D[2],m+1-v)
                    out[key]+=fac*w
    return clean(out)
# W_i=b integral_t^1 w^(b-1) S_i. Output indices 0,1=t^b S_i, 2,3=W_i.
def plus2(A,n):return ((n+b,0),(-b,n+2*b))
def plus3(A,n):return ((n+8*b,0),(-b,n+2*b))
def twoback(M):
    (a,_),(c,d)=M
    return ((one/a,zero()),(-c/(a*d),one/d))
@lru_cache(None)
def wint(n):
    if n==-1:return [{(2,0):one},{(3,0):one}]
    out=[defaultdict(zero)for i in range(2)]
    if n>=0:
        a=n;V=wint(a-1);A=plus2(0,a);B=twoback(plus3(0,a+1));sg=1
    else:
        a=n+1;V=wint(a);A=plus3(0,a+1);B=twoback(plus2(0,a));sg=-1
    for i in range(2):
        for j in range(2):
            out[i][j,a]+=B[i][j]*b*sg
            out[i][j,a+1]-=B[i][j]*b*sg
            for k in range(2):inc(out[i],V[k],B[i][j]*A[j][k])
    return list(map(clean,out))
@lru_cache(None)
def armint(args):
    n,j,l,wp,tp,lp,yp=args
    out=defaultdict(zero)
    for (i,a),v in sint(n,j,l).items():
        for (k,p),f in wint(a+wp)[i].items():
            out[k,p+tp,lp,yp]+=v*f
    return clean(out)

def tconn():
    P=s.Matrix([[0,0,0,0],[-1,1,0,0],[-1,0,-1,0],[0,-1,0,-1]])
    R=s.diag(0,-7,-7,-7)
    return P,R
def bconn():
    P,R=tconn();I=s.eye(4)
    return (s.diag(-2*I,P)+s.zeros(4,8).col_join(R.row_join(s.zeros(4))),
        (2*I).row_join(-2*I).col_join((-R).row_join(R)),s.zeros(8))

# Reduce t integrals by identifying analytic finite parts in a regulator delta*b.
# Auxiliary delta derivative at delta=0 is needed only when contracted with
# the exponent-0 projector of the dlog(t) period.
def smrow(L):
    return [[(i,Q(str(v))) for i,v in enumerate(row)if v]for row in L.tolist()]
def matmul(P,row):
    out=defaultdict(zero)
    for i,v in row.items():
        for j,h in P[i]:out[j]+=v*h
    return clean(out)
def accumulate(out,row,f=1):
    for i,v in row.items():out[i]+=v*f
def maction(a,P,initial,der=False):
    # -b*((a+b*P)^-1) on a row. The derivative is under P -> P+delta I.
    row={initial:one}
    z=defaultdict(zero)
    coef=-b/a
    for j in range(8):
        if der:accumulate(z,row,coef*(-b/a)*(j+1))
        else:accumulate(z,row,coef)
        row=matmul(P,row);coef*=-b/a
        if not row:break
    return clean(z)

def tperiods(system=None):
    P,R=tconn()
    M=[P,R,2*s.eye(4)] if system is None else system
    d=M[0].rows
    K=[smrow(m)for m in M]
    H=[smrow(q)for q in [*M,sum(M,s.zeros(d))]]
    # poles in t at 0,1,Y. Return Y powers and (1-Y) powers.
    @lru_cache(None)
    def partial(T):
        a,c,d=T
        if c<0 and d<0:
            # 1/((t-1)(t-Y))=(1/(t-1)-1/(t-Y))/(1-Y)
            p=[((a,c,d+1),1,0,-1),((a,c+1,d),-1,0,-1)]
        elif a<0 and c<0:
            p=[((a+1,c,d),1,0,0),((a,c+1,d),-1,0,0)]
        elif a<0 and d<0:
            p=[((a+1,c,d),1,-1,0),((a,c,d+1),-1,-1,0)]
        elif c>0:p=[((a+1,c-1,d),1,0,0),((a,c-1,d),-1,0,0)]
        elif d>0:p=[((a+1,c,d-1),1,0,0),((a,c,d-1),-1,1,0)]
        elif a>0 and c<0:p=[((a-1,c+1,d),1,0,0),((a-1,c,d),1,0,0)]
        elif a>0 and d<0:p=[((a-1,c,d+1),1,0,0),((a-1,c,d),1,1,0)]
        else:return {(1 if c else 2 if d else 0,a+c+d,0,0):1}
        out=Counter()
        for A,v,t,l in p:
            for (i,n,u,w),g in partial(A).items():out[i,n,t+u,l+w]+=v*g
        return {k:v for k,v in out.items()if v}
    # Projection on the zero modes at t=0. The delta residue is determined
    # by the other two periods, even for the extra moving pole.
    U=s.Matrix.hstack(*M[0].nullspace())
    Z=s.Matrix.hstack(*M[0].T.nullspace()).T
    proj=U*(Z*U).inv()*Z
    A=-M[1].row_join(M[2])
    residue=proj*A
    V=(M[0]+proj).inv()*(A-residue)
    @lru_cache(None)
    def rec(i,n,k,der=False):
        if n==-1:
            if der:return {(a,0,0):one*Q(str(c))for a,c in enumerate(residue[k,:])if c}if i==0 else {}
            if i:return {(d*(i-1)+k,0,0):one}
            r={(a,0,0):one*Q(str(c) )for a,c in enumerate(V[k,:])if c}
            for a,c in enumerate(U[k,:]):
                if c:r[2*d+a,0,0]=one*Q(str(c))
            return r
        out=defaultdict(zero)
        for j in range(3):
            if i==j:continue
            E=[0,0,0];E[i]=n+1;E[j]-=1
            inv=maction(n+1,H[i if n<0 else 3],k)
            val=matmul(K[j],inv)
            extra=defaultdict(zero)
            if not der:
                accumulate(extra,matmul(K[j],maction(n+1,H[i if n<0 else 3],k,True)) if n>=0 or i==0 else {})
                if j==0:accumulate(extra,inv)
            for (ii,nn,p,q),a in partial(tuple(E)).items():
                if i==ii and n==nn:
                    assert n>=0 and (p,q,a)==(0,0,1)
                    continue
                for src,mode in ((val,der),(clean(extra),True)):
                    for l,u in src.items():
                        for (f,r,s0),g in rec(ii,nn,l,mode).items():out[f,p+r,q+s0]+=g*a*u
        return clean(out)
    @lru_cache(None)
    def project(k,a,c,d):
        out=defaultdict(zero)
        for (i,n,r,u),j in partial((a,c,d)).items():
            for (f,v,w),z in rec(i,n,k).items():out[f,r+v,u+w]+=z*j*(-1)**((c+d)%2)
        return clean(out)
    return project

def mid(table=None):
    A=compile3(table);B=angles(A)
    T=reduce_both(B,first_only=True)
    print('r stages',len(A),len(B),len(T),flush=True)
    W=defaultdict(zero)
    for ((idx,*args),i,(x,y,z)),w in T.items():
        for key,c in armint(tuple(args)).items():W[idx,i,x,y,z,key]+=w*c
    W=clean(W)
    print('before t',len(W),'min prec',min(v.prec for v in W.values()),flush=True)
    Y=defaultdict(zero)
    project=tperiods()
    for (idx,i,x,y,z,key),v in W.items():
        for (j,r,q),w in project(*key).items():Y[idx,j*16+i,(x+r,y+q,z)]+=v*w
    Y=clean(Y)
    print('after t',len(Y),Counter((i//16,next(j for j,w in enumerate(v.coeffs())if w))for (idx,i,k),v in Y.items()),flush=True)
    assert not any(i>=128 and any(v[j]for j in range(9))for (idx,i,k),v in Y.items())
    return {k:v for k,v in Y.items()if k[1]<128}

# C_n=b integral s^n(s-w)^b(1-s)^(6b) ds from w to 1.
# 0: S0=(1-w)^(7b) Gamma(1+b)Gamma(1+6b)/Gamma(1+7b), 1: S1=C_-1.
def inc(out,t,c=1,n=0):
    for (i,a),v in t.items():out[i,a+n]+=c*v
@lru_cache(None)
def C(n):
    if n==-1:return {(1,0):one}
    if n==0:return {(0,0):b/(1+7*b),(0,1):-b/(1+7*b)}
    out=defaultdict(zero)
    if n>0:
        p=n-1;t=one/(p+2+7*b)
        inc(out,C(p),t*(p+1+b))
        inc(out,C(p),t*(p+1+6*b),1)
        if p:inc(out,C(p-1),-p*t,1)
    else:
        p=n+1;t=Q(1,p)
        inc(out,C(p),t*(p+1+b),-1)
        inc(out,C(p),t*(p+1+6*b))
        inc(out,C(p+1),-t*(p+2+7*b),-1)
    return clean(out)
@lru_cache(None)
def sc(n):
    if n==0:return {(0,0):one}
    out=defaultdict(zero)
    if n>0:
        inc(out,C(n-1));inc(out,sc(n-1),1,1)
    else:
        inc(out,sc(n+1),1,-1);inc(out,C(n),-1,-1)
    return clean(out)
@lru_cache(None)
def sint(n,j,l):
    from math import comb
    out=defaultdict(zero)
    for k in range(l+1):
        f=comb(l,k)*(-1)**k
        if not j:inc(out,sc(n+k),f)
        else:
            for a in range(j):inc(out,C(n+k+a),f*comb(j-1,a)*(-1)**(j-1-a),j-1-a)
    return clean(out)
