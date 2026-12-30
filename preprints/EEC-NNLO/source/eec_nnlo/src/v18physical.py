"""Physical RR. Reference interior integrand for the C weight or a smooth angular test.
Three direction cosines and six log variables. No angular densities or Born prefactor
included here. Use h>1 or the normalized endpoint distributions in v18physical.md.
"""
from v18cert import *
import math
from itertools import combinations
load=lambda name:json.loads((root/f'results/v18{name}.json').read_text())
atlas=load('cert')['atlas']
trees=[tuple(L) for L,V,F,M in atlas]
@lru_cache(None)
def nodes(L):
    T=[1,2,4,8,16]+list(L)
    out=[]
    for m in sorted(list(L)+[31],key=int.bit_count):
        a,b=sorted([v for v in T if v&m==v and v!=m and not any(v!=u!=m and v&u==v and u&m==u for u in T)])
        out.append((m,a,b))
    return out
def cross(a,b):
    return [l for l,(i,j)in enumerate(edges)if (a>>i&b>>j&1)or(a>>j&b>>i&1)]
@lru_cache(None)
def indices(L):
    return [(cross(a,b),cross(m,m))for m,a,b in nodes(L)]
def smooth(v):
    if v<=0:return 0.
    if v>=1:return 1.
    x,y=np.exp(-1/v),np.exp(-1/(1-v))
    return x/(x+y)
def partition(D):
    def weight(L):
        w=1.
        for pair,inside in indices(L):
            size=(sum(D[i]**8 for i in inside))**.125
            for j in pair:
                w*=smooth((32*D[j]/size-1)*22/10)
                if not w:return 0.
        return w
    w=np.array([weight(L)for L in trees]);assert sum(w)>0
    return w/sum(w)
def dirs(cosines):
    a,b,c=cosines
    x,y,z=[math.sqrt(1-t*t) for t in cosines]
    return np.array([[1,0,0],[a,x,0],[b,c*y,z*y]])
def angles(L,t,cosines):
    # Each child keeps its smallest label. Opposite stereographic poles.
    R={31:1.};Y=np.zeros((5,3))
    signs=np.ones(5);vec=dirs(cosines)
    for m,i,j in nodes(L)[::-1]:
        if m==31:
            for l in range(5):
                if j>>l&1:signs[l]=-1
            continue
        parent=min((u for u in R if u&m==m),key=int.bit_count)
        r=L.index(m);R[m]=R[parent]*t[r]
        for l in range(5):
            if j>>l&1:Y[l]+=math.sqrt(R[m])*vec[r]
    d=1+(Y**2).sum(1)
    W=np.column_stack([2*Y/d[:,None],signs*(2/d-1)])
    D=np.array([sum((W[i]-W[j])**2)/4 for i,j in edges])
    return D,prod(R.values())/prod(d)**2
def sectors():
    for n,(L,V,F,M) in enumerate(atlas):
        orbit={den(L,m)for m,g in maps23}
        if tuple(L)!=min(orbit):continue
        for i,row in enumerate(F):
            mat=np.array(V)[row]
            yield n,i,len(orbit),mat,[M[j]for j in row]
@lru_cache(None)
def compile_trace():
    P=np.array([[m[1<<i|1<<j] for i,j in edges]for m,g in maps5])
    M=np.array([[int(u>>i&u>>j&1)for i,j in edges]for u in range(32)])
    E=np.array([m for m,g in maps5])
    shapes={};mon={};cols={};rows=[]
    for c,k,e,p in blocks(False):
        for m,w in p.terms():
            rows.append((cols.setdefault((c,k),len(cols)),shapes.setdefault(e,len(shapes)),mon.setdefault(tuple(map(int,m)),len(mon)),np.longdouble(str(w.numerator))/int(w.denominator)))
    U=np.array([list(e)+[31]*(6-len(e))for e in shapes])
    G=np.array([[j for j,u in enumerate(m)for _ in range(u)]+[10]*(4-sum(m)) for m in mon])
    A,B,H,K=zip(*rows)
    return P,M,E[:,U],G,np.array(A),np.array(B),np.array(H),np.array(K),list(cols)
def trace(s,h):
    P,M,E,G,A,B,H,K,cols=compile_trace()
    masses=M@np.array(s,dtype=np.longdouble)
    X=np.column_stack([masses[P],np.ones(len(P))])
    masses[31]=1
    den=1/np.prod(masses[E],axis=-1);num=np.prod(X[:,G],axis=-1)
    val=(den.T@num)[B,H]*K/120
    ans=Counter()
    for i,(c,k)in enumerate(cols):
        ans[c]+=(1-h)**k*val[A==i].sum()
    return dict(ans)
def interior(sec,logs,cosines,h,test=lambda z:6*z*(1-z),density=False):
    n,i,orbit,V,lab=sec
    q=np.exp(np.array(logs)@V)
    bound=np.array([11]*3+[32768]*3)
    t=q*bound/(bound+1-bound*q)
    D,J=angles(trees[n],t[3:],cosines)
    w=partition(D)[n]
    if not w:return {}
    a=[1.,1.,*t[:3]]
    s=D*[a[i]*a[j] for i,j in edges]
    S=sum(s);s/=S
    anchor=[smooth(110*x-10)for x in s]
    if not anchor[0]:return {}
    w*=anchor[0]/sum(anchor)
    x=np.zeros(5)
    for (i,j),v in zip(edges,s):x[i]+=v;x[j]+=v
    W=sum(x[i]*x[j]/2*test(v/x[i]/x[j])for v,(i,j)in zip(s,edges))
    w*=10*orbit*abs(round(np.linalg.det(V)))*prod(1+t)*W
    w*=(math.gamma(2*h)/math.gamma(h)**2)**3*(J*prod(a)**2/S**5)**h
    # stripped removes all b-dependent radial powers, retains angular Gram weight externally
    if not density:w/=np.exp((h-1)*sum(v*load_rate[j]for v,j in zip(logs,lab)))
    return {c:w*p for c,p in trace(s,h).items()}
load_rate=[r['weight']for r in load('cert')['rates']]
if __name__=='__main__':
    S=list(sectors());print(len(S),sum(row[2]for row in S))
    for sec in S[:2]:
        print(sec,interior(sec,[-.5]*6,(.3,-.2,.6),1.04))
