"""Exact Gaussian tilt of the overlapping 02,13 terms. b=-epsilon."""
from v20jetF import table,defaultdict,Counter,lru_cache,product
from flint import fmpq_series as S, fmpq as Q,ctx
from math import comb
ctx.cap=12
b=S([0,1]); h=1+b
def blank():return S([])
def clean(R):return {k:v for k,v in R.items()if v.coeffs()}
# Keys: E,U,V,W index, A,B,1+A,1+B,1+A+B
seed={(0,0,0,0,0,0):b*b}
def put(out,R,fac=1,a=0,c=0,g=0,j=0,k=0):
    for (i,x,y,u,v,z),w in R.items():
        out[i,x+a,y+c,u+g,v+j,z+k]+=w*fac

@lru_cache(None)
def leg(c,k,flip=False):
    if flip:return {(2 if i==1 else i,y,x,v,u,z):w for (i,x,y,u,v,z),w in leg(c,k).items()}
    out=defaultdict(blank)
    if c>0:
        put(out,leg(c-1,k+1))
        put(out,leg(c-1,k),-1,g=1)
    elif c<0:
        put(out,seed,b/(b+c),c=c,k=k)
        put(out,leg(c+1,k-1),(3*b-k)/(b+c))
    elif k>0:
        put(out,seed,b/(k-2*b),k=k)
        put(out,leg(c,k-1),(k-3*b)/(k-2*b),g=1)
    elif k<0:
        K=k+1
        put(out,leg(0,K),(K-2*b)/(K-3*b),g=-1)
        put(out,seed,-b/(K-3*b),g=-1,k=K)
    else:out[1,0,0,0,0,0]=b*b
    return clean(out)

@lru_cache(None)
def both(a,c,k):
    if c<0 or (c>0 and not a):
        return {(i if i in (0,3) else 3-i,y,x,v,u,z):w for (i,x,y,u,v,z),w in both(c,a,k).items()} if a>=0 else lower(a,c,k)
    return lower(a,c,k)

def lower(a,c,k):
    out=defaultdict(blank)
    if a<0:
        put(out,leg(c,k),b/(a+b),a=a)
        put(out,both(a+1,c,k-1),(3*b-k)/(a+b))
    elif a>0:
        # Use the prefactor b^2 in seed to defer removable poles to the end.
        K=k+1
        put(out,leg(c,K),b/(K-3*b),a=a-1)
        for key,u in both(a-1,c,K).items():
            out[key]-=u*(b+a-1)/(K-3*b)
    elif k>0:
        put(out,leg(0,k),b/(k-b))
        put(out,leg(0,k,True),b/(k-b))
        put(out,both(0,0,k-1),(k-3*b)/(k-b))
    elif k<0:
        K=k+1
        put(out,leg(0,K),-b/(K-3*b))
        put(out,leg(0,K,True),-b/(K-3*b))
        put(out,both(0,0,K),(K-b)/(K-3*b))
    else:out[3,0,0,0,0,0]=b*b
    return clean(out)

@lru_cache(None)
def beta_powers(p,r,i,j,k):
    out=defaultdict(blank)
    for d in range(max(p,1)):
        for z in range(max(r,1)):
            w=(-1)**(d+z)*comb(max(0,p-1),d)*comb(max(0,r-1),z)
            if p and r:
                put(out,both(i+1-p+d,j+1-r+z,k),w,a=p-1-d,c=r-1-z)
            elif p:
                put(out,leg(i+1-p+d,k,True),b*w,a=p-1-d,c=j)
            elif r:
                put(out,leg(j+1-r+z,k),b*w,a=i,c=r-1-z)
            else:put(out,seed,b*b*w,a=i,c=j,k=k)
    return clean(out)

def wick(L,M):
    # Coefficients of the 02 and 13 Jacobi vectors relative to the 01 projection.
    yield (0,0,0,0,0,0),1
    i=L[0]+M[0];j=L[1]+M[1]
    yield (1,0,-i,0,0,i),(-1)**i
    yield (0,1,0,-j,j,0),(-1)**j

def tensor(lines,e):
    E=(0,0)
    if not lines:
        yield 0,1,[]
    elif len(lines)==1:
        x=lines[0]
        yield 0,h,[(x,x)]
        yield 1,e,[(x,E),(x,E)]
    else:
        x,y=lines
        yield 0,h*h,[(x,x),(y,y)]
        yield 0,h,[(x,y),(x,y)]
        yield 1,e*h,[(x,x),(y,E),(y,E)]
        yield 1,e*h,[(y,y),(x,E),(x,E)]
        yield 1,2*e,[(x,y),(x,E),(y,E)]
        yield 2,e*(e-1),[(x,E),(x,E),(y,E),(y,E)]

@lru_cache(None)
def angular(n,D):
    p,u,v,r,w=D
    p,r=-p,-r
    assert min(p,r,u,v,w)>=0
    d=n-3-sum(D)
    assert d in range(3)
    e=d-3*b
    lines=[(0,1)]*u+[(1,0)]*v+[(1,1)]*w
    assert len(lines)<=2
    out=defaultdict(blank)
    rise=1
    for j in range(d):rise*=1-2*b+j
    for k,f,T in tensor(lines,e):
        for V in product(*(tuple(wick(*W)) for W in T)):
            i,j,a,c,q,y=[sum(m[l]for m,_ in V)for l in range(6)]
            s=1
            for m,t in V:s*=t
            for (g,A,B,U,V,Z),coef in beta_powers(p,r,i,j,d-k).items():
                out[g,A+a+p,B+c+r,U,V,Z,q,y]+=coef*f*s*rise
    return {key:val/(b*b)for key,val in clean(out).items()}

def oriented(J,X,D):
    if min(D[1:3])<0:
        if J==(7,):
            X=(X[1],X[0],X[2],X[3])
            D=(D[2],D[3],D[0],D[1],D[4])
        else:
            assert not J or J==(13,)
            X=(X[0],X[1],X[3],X[2])
            D=(D[1],D[0],D[3],D[2],D[4])
    return X,D

def build():
    T=defaultdict(blank)
    for n,J,X,D,l,num,den in table(False):
        X,D=oriented(J,X,D)
        p,r=-D[0],-D[3]
        f=Q(num,den)*b**l
        i,j,k,m=X
        q0=7-n+i+j+k-J.count(5)-J.count(7)
        y0=7-n+i+j+m
        u0=-3-i-k-2*p
        v0=-3-j-m-2*r+J.count(7)+J.count(13)
        for (g,A,B,U,V,Z,q,y),w in angular(n,D).items():
            # q,y,1+q; B,B+1,B+q,B+q^2; A,A+1,A+1-q,A+1+B.
            K=q0+q,y0+y,0,B+m,V-J.count(7),v0,-J.count(13),A+k,U,u0,Z
            T[(n,J),g,K]+=f*w
    return clean(T)

if __name__=='__main__':
    T=build()
    print(len(T),min(v.prec for v in T.values()),Counter(key for key,g,K in T))
    print([(min(a),max(a))for a in zip(*(K for key,g,K in T))])
