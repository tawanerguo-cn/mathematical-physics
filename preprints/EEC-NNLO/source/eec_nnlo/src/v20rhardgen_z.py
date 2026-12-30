"""Physical-angle transport for the eight compressed full RR m=1 groups.
The common factor (1-z)^b is kept outside the power series. All other factors restored.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen_seq import *
from functools import lru_cache
def operator(row):
    P=decode(row['num']);D=decode(row['den']);s=row['s']
    # Remove the scalar b-valuation before forming the shift recurrence.
    for U in (P,D):assert U
    v=sum(min(int(m[1])for m,x in U.terms()) for U in (P,D))
    def shift(U,d):
        return sum((u*(N+d)**int(i)*b**int(j) for (i,j),u in U.terms()),start=S.constant(0))
    A=(N+(s+3)*b)*(N-1-s*b)*shift(P,-1)*D
    B=(N+1+2*b)*(N-3*b)*shift(P,1)*D
    # Kill the two exceptional low x coefficients before the Pfaff pullback.
    # The shifted term sees theta*x=x*(theta+1).
    return (N*(N-1)*A)//b**v,(N*(N+1)*B)//b**v
def dense(V,n):
    T=defaultdict(lambda:[Q(0)]*n)
    for (i,j),w in V.terms():
        if j<n:T[int(i)][int(j)]+=w
    return [Series(T[i],prec=n)for i in range(max(T)+1)]
def dot(C,Y):
    return sum(a*v for a,v in zip(C,Y))
def plain(row,n,cap):
    """b^6 B_n R(n) with Gamma correction stripped, regular at the origin."""
    args=row['init'].get(str(n),(row['num'],row['den']))
    p,q=(eval_at(decode(t),n) for t in args)
    if not p:return Series([],prec=cap)
    i=next(h for h,v in enumerate(q.coeffs())if v)
    u,j=6,i
    if j>u:
        assert all(not p[h]for h in range(j-u))
        v=p.coeffs()[j-u:]
    else:v=[0]*(u-j)+p.coeffs()
    r=Series(v,prec=cap)/Series(q.coeffs()[j:],prec=cap)
    s=row['s']
    for l in range(n):
        r*=-Series([1+l,2],prec=cap)/Series([1+l,3+s],prec=cap)
        r*=(Series([l,-3],prec=cap)/Series([l,-s],prec=cap))if l else Q(3,s)
    return r
def advance(row,N,cap=7):
    """Stream the coefficients of (1-y)^(-lambda) x^k Q at x=y/(1-y), with
    the common C(b) stripped and multiplied by b^6 for Laurent bookkeeping."""
    ctx.cap=max(ctx.cap,cap+1)
    k=row['shift'];lam=Series([3-k,2],prec=cap)
    A,B=operator(row)
    a,h=dense(A,cap),dense(A-B,cap);m=max(len(a),len(h))
    prev=[Series([],prec=cap)for i in range(m)]
    for n in range(N+1):
        level=[Series([],prec=cap)];r=lam+n-1
        for i in range(1,m):level.append(n*level[-1]-r*prev[i-1])
        if n<8:
            u=Series([],prec=cap);w=Series([1],prec=cap)
            for i in range(n,-1,-1):
                u+=w*plain(row,i,cap)
                w*= (lam+i-1)/(n-i+1)
        else:
            den=Series(eval_at(A,n),prec=cap)
            assert den[0]
            u=(dot(h,prev)-dot(a,level))/den
        prev=[v+u*n**i for i,v in enumerate(level)]
        assert u.prec>=cap
        yield u
def angle_core(row,N,cap=7):
    k=row['shift'];ctx.cap=max(ctx.cap,cap+1)
    lam=Series([3-k,2],prec=cap);J=Series([3,4],prec=cap)
    w=Series([1],prec=cap)
    for n,u in enumerate(advance(row,N,cap)):
        yield w*u
        w*=(lam+n)/(lam+J+n)
@lru_cache(None)
def norm(k,level):
    from v20rhardall_solve import transform
    G=transform(-k,-k,level)
    c=[sy.S.One]
    for n in range(1,level+1):
        c.append(sy.expand(sum(((-1)**h*(3-3**h)*sy.zeta(h)*c[n-h]for h in range(2,n+1)),sy.S.Zero)/n))
    return [sy.expand(sum(c[j]*G[n-j]for j in range(n+1)))for n in range(level+1)]
def stream_angle(i,c,through,top=0):
    """[z^(p+b)] E/(1-z)^b. Starts at p=-k and ends at p=through."""
    row=lookup(i,c);k=row['shift'];level=6+top
    assert level>=0
    G=norm(k,level)
    for n,v in enumerate(angle_core(row,through+k,level+1)):
        val={}
        for j in range(level+1):
            s=sy.expand(sum(sy.Rational(str(v[h]))*G[j-h]for h in range(j+1)))
            if s:val[str(j-6)]=str(s)
        yield n-k,val
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('group',type=int);p.add_argument('color',type=int)
    p.add_argument('power',type=int);p.add_argument('--top',type=int,default=0)
    a=p.parse_args()
    for j,q in stream_angle(a.group,a.color,a.power,a.top):print(j,q,flush=True)
