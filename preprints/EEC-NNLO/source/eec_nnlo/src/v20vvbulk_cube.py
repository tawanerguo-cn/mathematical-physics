"""Positive joint angular/loop charts of bare RV. Integer and rational parts."""
from v20vvbulk import *
from v20vvbulk_build import folder
from math import gcd
from v4toric import refine,determinant
from itertools import accumulate
from functools import cache

family=((2,2),(1,1,1),(1,1,2),(1,2,1),(1,1,1,1))
labels=(*colors,'S')
def name(k): return ''.join(map(str,k))
def rawpath(k):return root/'results'/('v20vvbulk_cube'+name(k)+'.json.gz')
def chain(k):return tuple((1<<i)-1 for i in accumulate(k,initial=0))
def mapperm(p): return tuple(masks.index(perm(m,p))for m in masks)
def reflect(M):return tuple(M[-1]^j for j in M[::-1])
@cache
def assignments(M,k):
    out=[]
    for p in permutations(range(4)):
        A=tuple(perm(m,p)for m in M)
        if A==chain(k):rev=False
        elif reflect(A)==chain(k):rev=True
        else:continue
        h=mapperm(p)
        out.append((tuple(h.index(i)for i in range(10)),rev))
    return out
@cache
def images(k):
    M=chain(k);res={}
    for p in permutations(range(4)):
        A=tuple(perm(m,p)for m in M)
        res.setdefault(min(A,reflect(A)),mapperm(p))
    assert len(res)*len(assignments(M,k))==24
    return tuple(res.values())
@cache
def fac(n,m,d):
    u=n-2-m
    if u==-1:
        return Poly([4,2])**d*Poly([1,-1,1,-1,1,-1,1,-1,1])
    assert u>=0
    return -Poly([4,2])**d*prod(Poly([i,-1])for i in range(u))
def convert(groups,k):
    """Fully expand only small rank kernels. Numerators are homogeneous on the simplex."""
    N=len(k)+1
    R=ctx.get(('p','q','r','v','w','x','D')+tuple('a'+str(i)for i in range(N)))
    s=R.gens()[:6];D=R.gens()[6];aa=R.gens()[7:];zero=R.constant(0)
    merged=defaultdict(Poly)
    for (col,ext,M),row in groups.items():
        if not assignments(M,k):continue
        L=[sum((q for q,m in zip(aa,M)if m>>i&1),zero)for i in range(4)]
        U=sum(y*L[i]*L[j]for y,(i,j)in zip(s,edges))
        V=[-sum(y*L[i+j-l]for y,(i,j)in zip(s,edges)if l in (i,j))for l in range(4)]
        tab={G:R.from_dict({e+(0,)*N:w for e,w in vals.items()if w})for G,vals in row.items()}
        m=0
        while tab:
            new=defaultdict(lambda:R.constant(0))
            value=zero
            for G,t in tab.items():
                e,*B=G
                value+=t*U**e*prod(x**j for x,j in zip(V,B))
                if e:new[(e-1,*B)]+=t*e*(e-1+D/2+sum(B))/(m+1)
                for y,(i,j)in zip(s,edges):
                    if B[i]*B[j]:
                        bb=B.copy();bb[i]-=1;bb[j]-=1
                        new[(e,*bb)]+=t*y*B[i]*B[j]/(m+1)
            for exp,w in value.terms():
                e=tuple(map(int,exp))
                a=e[7:]
                P=tuple((e[j]if j<6 else 0)-ext.count(h)for j,h in enumerate(masks))
                v=fac(N,m,e[6])*w/4
                # Every chain image stands for its whole stabilizer.
                for h,rev in assignments(M,k):
                    merged[labels.index(col),m,a[::-1] if rev else a,tuple(P[j] for j in h)]+=v
            tab=new;m+=1
    return {key:v for key,v in merged.items()if v}

def save(k,ids,data):
    with gzip.open(rawpath(k),'wt',encoding='utf-8')as f:
        json.dump(dict(ids=ids,terms=[(*key,[str(q)for q in v.coeffs()])for key,v in sorted(data.items())]),f)
def readcube(k):
    with gzip.open(rawpath(k),'rt',encoding='utf-8')as f:
        return {(c,m,tuple(a),tuple(p)):Poly(list(map(Q,x)))for c,m,a,p,x in json.load(f)['terms']}

def reportcube(k):
    g,c,ids=pack({k,k[::-1]})
    t=time.time()
    data=convert(g,k)
    print('converted',k,'rows',len(ids),'groups',len(g),'monomials',len(data),'seconds',time.time()-t,flush=True)
    save(k,ids,data)
    print(Counter((c,m)for c,m,a,p in data),len(set(p for c,m,a,p in data)),len(images(k)),flush=True)

def phases():
    U,V,r=np.eye(3,dtype=int)
    o=0*r
    for sector in range(6):
        if sector<4:
            charts=[(U,V,o,o), (o,V,U,U)]
        elif sector==4:
            charts=[(U,V,o,o), (o,V,o,U), (o,o,U,2*U+V), (o,o,U,2*U+V)]
        else:
            charts=[(o,V,o,U), (o,o,V,U+V)]
        for chart,(x,y,h,jac)in enumerate(charts):
            for rev in range(2):
                theta=int(sector>=4)
                i,j=(1-theta)*(1-rev),(1-theta)*rev
                e=np.array([2*h+r,h+2*x+2*i*y,h,h+r+2*x+2*j*y,h+r,2*x+2*theta*y])
                w=5*h+3*r+4*x+2*y+jac
                v=4*h+2*r+4*x+2*y
                yield (sector,chart,rev),e,w,v

@cache
def subgraphs(k,paired):
    M=chain(k);N=len(M)
    if paired:
        assert k in ((1,1,1),(1,2,1))
        return tuple((x,x^1,y,y^1)for x in (0,1)for y in (2,3))
    return tuple((i,*[j for j in range(N)if j!=i]) for i in range(N))
def alpha_power(k,paired,t):
    n=len(k)+1
    dim=3+n-1-paired
    A=np.zeros((n,dim),int)
    for j,i in enumerate((t[1],t[3]) if paired else t[1:]):
        A[i,3+j]=1
    return A
@cache
def reduced_fan(dim,supp):
    R=tuple(tuple(int(i==j) for j in range(dim)) for i in range(dim))
    return tuple((T,determinant(T)) for T in refine(R,supp))

def minima(S):
    T=sorted(set(tuple(map(int,s))for s in S))
    return tuple(x for x in T if not any(y!=x and all(a<=b for a,b in zip(y,x))for y in T))

def cones(k,paired=False,fan=None):
    if fan is None:fan=reduced_fan
    M=chain(k);N=len(M)
    for descriptor,e,w,v in phases():
        for ori,o in enumerate(images(k)):
            H=e[list(o[:6])]
            for t in subgraphs(k,paired):
                A=alpha_power(k,paired,t)
                dim=A.shape[1]
                H0=np.pad(H,((0,0),(0,dim-3)))
                z=np.zeros(dim,int)
                h=[H0[list(mass(m))]for m in masks]+[z[None,:]]
                f=[x+A[i]+A[j]for i,j in combinations(range(N),2)
                   for m in (M[i]^M[j],)if m.bit_count()>=2
                   for x in h[masks.index(m)if m!=15 else 10]]
                supp=tuple(sorted(set(tup for t0 in h[6:10]+[f]for tup in [minima(t0)]if len(tup)>1),key=lambda x:(len(x),x)))
                for T,det in fan(dim,supp):
                    R=np.array(T,int)
                    H1=np.array([(a@R.T).min(0)for a in h[:10]])
                    F=(np.array(f)@R.T).min(0)
                    W=R[:,:3]@w+R[:,3:].sum(1)
                    V=R[:,:3]@v+F
                    yield (*descriptor,ori,t),R,det,H1,A@R.T,F,W,V

def homogenize(data,rank):
    out=defaultdict(Poly)
    for (c,m,a,p),v in data.items():
        n=len(a)
        for q in product(range(n),repeat=rank-2*m-sum(a)):
            A=tuple(a[i]+q.count(i)for i in range(n))
            out[c,m,A,p]+=v
    return {k:v for k,v in out.items()if v}

def chartrows(k,data,paired=False,fan=None):
    N=len(k)+1
    powers=np.array(list(set((*p,*a,m+2-N)for (c,m,a,p)in data)),np.int16)
    lookup={}
    def low(x):
        key=tuple(x)
        if key not in lookup:lookup[key]=int((powers@x).min())
        return lookup[key]
    for d,R,det,H,A,F,W,V in cones(k,paired,fan):
        X=np.vstack([H,A,F]).astype(np.int16)
        L=np.array([low(x)for x in X.T])+W
        assert np.all(V[L<=0]>0)
        yield d,R,det,L,V
if __name__=='__main__':
    import sys
    reportcube(tuple(map(int,sys.argv[1])))
