"""Two opposite collinear spectators with an internal soft loop.
The central Feynman parameter is set to one. The remaining positive integrals
start with z_5 + D z_10 + (sum X_i z_i)(sum Y_j z_j)."""
from v20backm4_chart import *
if __name__=='__main__':guard(900)
from v20rvjet_rat import R,poch,b
from math import factorial as fac,prod
import sys
from operator import add,sub

# Coordinates a,p,D,B=1+a,C=1+p,R=|sqrt(a)e+sqrt(pD)n|^2.
def v(s=''):return tuple(s.count(t)for t in 'apDBCR')
def plus(x,y):return tuple(map(add,x,y))
def minus(x,y):return tuple(map(sub,x,y))
def times(x,i):return tuple(t*i for t in x)
o=v()
lead={j:v(t)for j,t in {3:'',5:'',6:'a',9:'p',10:'D',12:'ap',7:'B',11:'C',13:'pB',14:'aC',15:'BC'}.items()}
rat={1:v(),4:v('a'),5:v('B'),2:v(),8:v('p'),10:v('C')}
def inc(j):
    if j in (5,10):return []
    Y=[]
    if j&5==5:Y.append((1,v(),1))
    if j&10==10:Y.append((1,v('D'),1))
    if j&12==12:Y.extend([(1,v('a'),1),(1,v('pD'),1),(1,v('R'),-1),(2,v('D'),1)])
    return Y

@lru_cache(None)
def ext(k,p,n,M):
    # k=s23 exponent, p=tuple(E), include the Mellin weight Sigma^(-3+n-b).
    if not M:return [(o,Poly([1]))]
    U=Counter({12:k})
    U.subtract(j for j in p if j in(7,11,13,14))
    U[15]=Poly([n-3,-1])
    T={(0,o):Poly([1])}
    for j0,c in U.items():
        if not c:continue
        f={(0,o):Poly([1])};shift=[(d,minus(y,lead[j0]),s)for d,y,s in inc(j0)]
        W=T.copy()
        for i in range(1,M+1):
            a=defaultdict(Poly)
            for (d,y),q in f.items():
                for t,g,s in shift:
                    if t+d<=M:a[t+d,plus(g,y)]+=q*s
            f=a
            comb=prod(c-u for u in range(i))*Q(1,fac(i))
            if not comb:break
            for (d,y),q in f.items():
                z=q*comb
                for (l,h),w in T.items():
                    if d+l<=M:
                        key=d+l,plus(y,h)
                        W[key]=W.get(key,Poly())+z*w
        T=W
    return [(y,q)for (d,y),q in T.items()if d==M and q]

@lru_cache(None)
def corr(mask,M):
    # Add a loop correction at fixed order in tau.
    p=len(mask);z=(0,)*p
    def bump(h,*j):return tuple(x+int(i in j)for i,x in enumerate(h))
    pairs=[]
    for i,g in enumerate(mask):
        for j,y in enumerate(mask):
            if (g&5)!=g or (y&10)!=y:continue
            for d,t,s in inc(g+y):
                pairs.append((i,j,d,t,s))
    K=Counter()
    U={(0,o,z):Q(1)}
    for j in range(M+1):
        H=dict(U)
        for k in range(M+1-j):
            for (l,t,w),x in H.items():
                if l==M:K[j,k,t,w]+=x
            W=defaultdict(Q)
            for (l,t,w),x in H.items():
                if l<M:
                    for i in range(p):W[l+1,t,bump(w,i)]+=x
            H=W
        W=defaultdict(Q)
        for (l,t,w),x in U.items():
            for i,r,d,h,s in pairs:
                if l+d<=M:W[l+d,plus(t,h),bump(w,i,r)]-=x*Q(s,j+1)
        U=W
    return tuple((*k,x)for k,x in K.items()if x)

@lru_cache(None)
def ratio(u,v0,m,t,w):
    return poch(-u,-1)*poch(-v0,-1)*poch(m+v0,1)*poch(t+u,1)/poch(w,1)
@lru_cache(60000)
def loop(mask,U,A):
    # u=P-A, v0=Q-A. P,Q are total powers of left and right parameters.
    u=sum(i for j,i in zip(mask,U)if j&5)-A
    v0=sum(i for j,i in zip(mask,U)if j&10)-A
    m,t=U[mask.index(5)],U[mask.index(10)]
    q=ratio(u,v0,m,t,sum(U)-A)
    r=(0,0,u,-v0,-u,0)
    f=1
    for j,e in zip(mask,U):
        r=minus(r,times(rat[j],e))
        if j not in(5,10):f*=fac(e-1)
    return r,q*f

@lru_cache(None)
def bchoose(r,k):
    return prod(Poly([r-j,-2])for j in range(k))*Q(1,fac(k))if k else Poly([1])
@lru_cache(22000)
def inner(mask,T,A,z,M):
    D=defaultdict(R)
    for j,k,e,w,sign in corr(mask,M):
        p=tuple(x+y+1 for x,y in zip(T,w))
        y,r=loop(mask,p,A+j)
        D[plus(y,e)]+=r*(bchoose(z,k)*sign)
    return tuple((i,q)for i,q in D.items()if q)

@lru_cache(75000)
def angular(n,key):
    a,p,d,i,j,r=key
    X=3-n-i;Y=3-n-j
    k=1+d
    m=-1-n+r
    A=1+a+k+m
    T=1+p-k
    D=(poch(k,2)*poch(1+m,-3)*poch(-k-m,2)/
       (poch(1-k,-1)*poch(-m,4)*poch(1+k+m,-1)))
    return D*poch(A,-1)*poch(X-A,3)*poch(T,-1)*poch(Y-T,3)/(poch(X,2)*poch(Y,2))

def process(row,rows):
    i,r,j,c,p,E,N,edge,g=row
    mask=tuple(q^N[c]for k,q in enumerate(N)if k!=c)
    E=tuple(E);base=tuple(-sum(lead[j][q]for j in E)for q in range(6))
    H=defaultdict(lambda:defaultdict(Poly));T=defaultdict(R)
    for (col,k,A,m,v0),w in rows.items():
        if not w:continue
        a,p0,d=m[3]+m[5],m[2]+m[5],m[4]
        U=v0[:c]+v0[c+1:]
        powH=2*A-len(N)-sum(v0)
        for n in range(k,1):
            for b0 in range(n-k+1):
                facs=inner(mask,U,A,powH,b0)
                for e,s in ext(m[5]-E.count(12),E,n,n-k-b0):
                    h=plus(plus(base,(a,p0,d,0,0,0)),e)
                    t=w*s
                    for x,fct in facs:
                        # Store the compact gamma key before the final rational sum.
                        y=plus(x,h)
                        H[col,n][y,fct]+=t
    out=defaultdict(R)
    for (col,n),S in H.items():
        D=defaultdict(R)
        for (key,a),q in S.items():
            if q:D[key]+=a*q
        for x,q in D.items():
            if q:out[col,n]+=angular(n,x)*q
    return {k:q for k,q in out.items()if q}

def encode(q):
    k=next(x for x in q.v.coeffs()if x)
    return [list(map(str,(z/k).coeffs()))for z in(q.u,q.v)]
def decode(q):return R(*(Poly(list(map(Q,z)))for z in q))
def run(ids=()):
    t=time.monotonic()
    for i in sorted({v[0]for v in matched()if v[3]>=0}):
        if ids and i not in ids:continue
        dest=filename(f'A_{i}.json')
        if dest.exists():continue
        z=[]
        for row,rows in read(i):
            if row[3]<0:continue
            y=process(row,rows)
            z.append([row,[[c,n,encode(a)]for (c,n),a in sorted(y.items())]])
            print(i,len(rows),len(y),min((q.val()for q in y.values()),default=999),round(time.monotonic()-t,2),flush=True)
            del y,rows
        dest.write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='utf8')
        inner.cache_clear()
if __name__=='__main__':run(list(map(int,sys.argv[1:])))
