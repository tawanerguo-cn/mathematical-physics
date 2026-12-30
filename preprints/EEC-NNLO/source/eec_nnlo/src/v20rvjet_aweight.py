"""Weights of the four ordinary and the pinched pentagon boxes."""
from v20rvjet_apush import *
from math import comb
@lru_cache(None)
def ser_r(w,v):
    # b^3 times a rational Laurent series, through b^7
    k=next(i for i,g in enumerate(v)if g)
    assert next((i for i,g in enumerate(w)if g),999)-k>=-3
    u=Series(list(w),prec=NQ+k+3)
    t=Series(list(v[k:]),prec=NQ+k+3)
    a=(u/t).coeffs()
    return Series([a[i+k-3]if 0<=i+k-3<len(a)else Q(0)for i in range(NQ)],prec=NQ)
def cv(x):return ser_r(tuple(x.u.coeffs()),tuple(x.v.coeffs()))
def aadd(*items):
    g={}
    for row in items:
        for (i,k,y),x in row.items():put(g,(i,k,y),x)
    return {k:w for k,w in g.items()if w}
def asc(row,c=1,u=0,z=0):return {(i+u,k+z,y):c*w for (i,k,y),w in row.items()if w and c}
def am(row):
    return aadd(asc(row,u=1),asc(row,z=1),asc(row,-2,1,1))
def ad0(row):return aadd(asc(row,u=1),asc(row,-1,z=1))
def ad1(row):return aadd(row,asc(row,-1,u=1),asc(row,-1,z=1))
@lru_cache(None)
def ang(j,n):
    a,c=[k*b for k in slopes(j)]
    if n==0:return {(0,0,0):R(1)}
    d=n-1;v=ang(j,d)
    p=asc(am(v),1+2*b+2*a+2*d+2*c)
    q=asc(v,-c)
    if d:r=asc(ad0(ad0(ang(j,d-1))),-a-d)
    elif a:r=asc(ad0({(0,0,basis(j).index(1)):R(1)}),-a)
    else:r={}
    if c:
        t=ad1({(0,0,basis(j).index(2)):R(1)})
        for l in range(d):t=aadd(t,asc(ad1(ad1(ang(j,l))),-1))
        r=aadd(r,asc(t,c))
    return asc(aadd(p,q,r),1/(1+2*b+a+c+d))
@lru_cache(None)
def angular_poly(j,x,y):
    assert x>=0 and y>=0,(j,x,y)
    return aadd(*(asc(ang(j,x+i),sign(i)*comb(y,i))for i in range(y+1)))
@lru_cache(None)
def atoms(A,nu):
    g,G,J=cut_atom(A,nu)
    # g1-gP-gB has a single rational coefficient by the uniqueness
    # of the residue at A=B. The two other entries are not independent.
    return g,G,[(p,i,v)for (p,i),v in J.items()if i<4]
def original(connected):
    D=defaultdict(lambda:Poly())
    for (E,M),terms in bank().items():
        if M!=(0,1,3,7)or int(max(E)>7)!=connected:continue
        for (core,k,X,Z,A,nu,eta),pol in terms:
            if E[0]==6:core=core[::-1];X=X[::-1];Z=Z[::-1];nu=nu[::-1]
            assert not Z[0]+Z[1]
            D[(A,nu,core+X+(-Z[2],0))]+=pol
    for key,pol in D.items():
        if pol:yield (*key,scalar(pol))
def weights(connected):
    T=[{}for i in range(3)]
    n,Gn=norm()
    for A,nu,(p,q,r,x,y,z,w,gram),coef in original(connected):
        assert gram==0
        g,G,K=atoms(A,nu)
        G=combine(Gn,G)
        for j in range(3):
            s0=int(j!=0)
            a=x+int(j!=2);d=y+int(j!=1);c=z+s0
            # x^a y^d r^c (1-r)^w and p^p q^q f^r.
            # Extra powers of u,z from the conditional angular polynomial.
            base0=(1+q+r+c,1+p+a+d+w,r,q,0)
            V=-2-a-d-c-w
            for (du,dz,l),v in angular_poly(j,a,d).items():
                weight=coef*v*n*g
                for P,i,op in K:
                    key=(add(base0,add(P,(0,0,dz,0,0)))+(0,du,c,V),4*l+i,G)
                    addterm(T[j],key,cv(weight*op))
    return [{k:v for k,v in t.items()if v.length()}for t in T]
if __name__=='__main__':
    t=time.time()
    W=weights(1)
    print('counts',list(map(len,W)),time.time()-t,flush=True)
    for j in range(3):
        E=BoxEuler(j);D=E.process(W[j])
        print(j,len(D),time.time()-t,flush=True)
        E.clear()
