from v4moments import files,load,unpack
from v4loop import colors
from v16geom import rays,ctx,supp
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
from collections import Counter,defaultdict
from multiprocessing import Pool
import json,numpy as np,time
root=Path(__file__).resolve().parents[1]
edges=tuple(combinations(range(4),2))
def mass(i):return tuple(j for j,(a,b)in enumerate(edges)if i>>a&1 and i>>b&1)
def perm(m,p):return sum((1<<j)for i,j in enumerate(p)if m>>i&1)
@lru_cache(None)
def orbits(ext,M):
 out={}
 for p in permutations(range(4)):
    e=tuple(sorted(perm(m,p)for m in ext))
    m=tuple(perm(m,p)for m in M)
    n=tuple(m[-1]^a for a in m[::-1])
    d=tuple(sorted(p.index(i)for i in (0,1)))
    key=e,min(m,n)
    if d not in out or key<out[d][0]:out[d]=(key,p,m>n)
 return out
@lru_cache(None)
def lower(e,E,m=0):
    a,*b=E;out={(e,E,m)}
    if a:out.update(lower(e,(a-1,*b),m+1))
    for k,(i,j) in enumerate(edges):
        if b[i] and b[j]:
            u=list(e);u[k]+=1;v=b.copy();v[i]-=1;v[j]-=1
            out.update(lower(tuple(u),(a,*v),m+1))
    return out
def inventory():
 shapes=defaultdict(list)
 for src in files:
    obj=load(files[src])
    for i,(c,e,M,tt)in enumerate(obj['rows']):
        if M[-1].bit_count()<2:continue
        S=set()
        for t in tt:
            v=t[3] if len(t)==4 else t[3:]
            assert len(e)+len(M)-3==sum(v)
            S.update(lower(tuple(v[:6]),tuple(v[6:])))
        row=np.array([(*u,*v,m)for u,v,m in S],dtype=np.int16)
        for det,(key,p,reverse)in orbits(tuple(e),tuple(M)).items():
            shapes[key].append((row,p,reverse))
 return shapes
def setup(key,moment=False):
 e,M=key;A=sorted(set(e));n=len(A)+len(M)+2+int(moment)
 X=ctx.get(tuple('p'+str(i)for i in range(n))+('z',));g=X.gens()
 x,y=g[:2];a=g[2:len(A)+2];t=g[2+len(A):2+len(A)+len(M)]
 z=g[n-1] if moment else g[-1]
 w=[X.constant(0)for _ in edges]
 for u,m in zip(a,A):
    for j in mass(m):w[j]+=u
 for i,j in combinations(range(len(M)),2):
    for k in mass(M[i]^M[j]):w[k]+=t[i]*t[j]
 f,b,c,d,r,l=w
 R=1+x;Y=1+y
 D=1+l*R
 T=D*(1+x*b+c)*(1+x*d+r)
 V=R*(D*f+x*d*b+r*c+l*(x*d+r)*(x*b+c))
 K=(Y+z)*T+y*z*V if moment else (Y-y*z)*T+y*z*V
 return [R,Y,D,K,sum(t)]+([1+z]if moment else []),t,w
@lru_cache(None)
def template(moment):
 X=ctx.get(tuple('g'+str(i)for i in range(10)))
 f,b,c,d,u,l,x,y,z,_=X.gens()
 D=1+l*(1+x)
 T=D*(1+x*b+c)*(1+x*d+u)
 V=(1+x)*(D*f+x*d*b+u*c+l*(x*d+u)*(x*b+c))
 K=(1+y+z)*T+y*z*V if moment else (1+y)*T+y*V
 return [np.array(supp(q),int)for q in (D,K)]
def costs(w,V,B,moment):
 # assign a uniform weight per edge direction, maximizing first vertices
 h=V[:,-1] if moment else 0*V[:,0]
 weight=np.stack([(V@np.array(supp(a)).T).min(1) if a else np.full(len(V),1000) for a in w]+[V[:,0],V[:,1],h])
 a,k=template(moment)
 X=np.vstack([a,k]);diff=np.vstack([a@weight-B[:,2],k@weight-B[:,3]])
 assert diff.min()>=0
 for j in range(6):
    q=X[:,j]>0
    gap=(diff[q]//X[q,j,None]).min(0)
    weight[j]-=gap
    diff-=X[:,j,None]*gap
 assert diff.min()>=0
 return -weight[:6]
def check(key,moment):
 e,M=key;N=len(M)
 P,t,w=setup(key,moment)
 V=np.array(rays(P));B=np.array([(V@np.array(supp(f)).T).min(1)for f in P]).T
 S=V[:,0]+2*V[:,1]+B[:,:5]@np.array([-3,-4,1,-2,-2])+(V[:,-1]if moment else 0)
 assert V[S<0].tolist()==[[0]*(2+len(set(e)))+[1]*N+[0]*int(moment)]
 assert all(min(v)>=0 and sum(v)==1 for v in V[S==0])
 assert not np.any(B[S==0])
 D=costs(w,V,B,moment)
 E=V@np.array([1,3]+[e.count(i)for i in sorted(set(e))]+[1]*N+[2]*int(moment))+B@np.array([-1,-3,2,-3,N-4]+[-1]*int(moment))
 U=V[:,2+len(set(e)):2+len(set(e))+N].T-B[:,4]
 worst=np.full(len(V),100000)
 for rows,p,rev in X[key]:
    W=U[::-1] if rev else U
    masks=[M[-1]^m for m in M[::-1]]if rev else M
    L=np.array([np.min([t for t,m in zip(W,masks)if m>>i&1],axis=0) if M[-1]>>i&1 else np.full(len(V),1000)for i in range(4)])
    H=np.array([D[edges.index(tuple(sorted((p[i],p[j]))))]for i,j in edges])
    G=np.array([mincost(i,D,L)for i in p])
    C=np.min([D[j]+L[i]+L[k]for j,(i,k)in enumerate(edges)],axis=0)
    W=np.vstack([H,C,G,-2*B[:,4]])
    worst=np.minimum(worst,(rows@W).min(0)+E)
 assert np.all(worst[S==0]>0)
 return [[v.tolist(),int(l),int(s)]for v,l,s in zip(V,worst,S)if l<=0 or s<0],len(V)
def mincost(i,D,L):
 return np.min([D[j]+L[k if i==a else a]for j,(a,k)in enumerate(edges) if i in (a,k)],axis=0)
def work(key):return [*key,*check(key,False),*check(key,True)]
def run():
 global X
 X=inventory()
 print(len(X),sum(map(len,X.values())),Counter((len(set(e)),len(m))for e,m in X),flush=True)
 with Pool(4)as p:
    Y=[]
    for i,v in enumerate(p.imap(work,sorted(X))):
        Y.append(v)
        if i%100==0:print(i,time.time(),flush=True)
 for j in [2,4]:print(sum(v[j+1]for v in Y),Counter(s for v in Y for w,l,s in v[j]),Counter(len(v[j])for v in Y),flush=True)
 (root/'results/v18rv_geom.json').write_text(json.dumps(Y)+'\n')
if __name__=='__main__':run()
