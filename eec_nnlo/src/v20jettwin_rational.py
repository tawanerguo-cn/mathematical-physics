"""Prepare the rational x,r,q coefficients with the two angular averages
in canonical Gauss form.  Remove one global b^-1 from the spectator sphere.
"""
from v20jettwin_ang import *
from v20jetsquare_reduce import Reduction
from flint import fmpq_series as Rat
import json,gzip

class Sphere(Reduction):
    @lru_cache(None)
    def gauss_u(self,i,j,flip):
        # average U^i V^j or U^i (1-V)^j, times b
        b=self.b;h=1+b
        if i==j==-1:return [(2 if flip else 1,0,2*(1+2*b))]
        assert min(i,j)>=-1
        def po(a,k):return prod((a+m for m in range(k)),start=self.one)
        if i==-1 or j==-1:
            i,j=sorted([i,j])
            v=(1+2*b)*po(h,j)/po(2*h-1,j)
        else:
            v=b*po(h,i)*po(h,j)/po(2*h,i+j)
        out=[]
        N=min(k for k in (i,j)if k>=0)
        for n in range(N+1):
            if flip:
                for k in range(n+1):out.append((0,k,v*comb(n,k)*(-1)**k))
            else:out.append((0,n,v))
            v*=Q((n-i)*(n-j),n+1)/(h+n)
        return out
    @lru_cache(None)
    def avg(self,u,v):
        # U^u/(1-U) V^(v-1)/(1-V); -1 represents a denominator 1-V.
        r=defaultdict(self.zero)
        a=[(-1,True,1)]+[(i,False,-1)for i in range(u)]
        b=[(-1,True,1)]+([(-1,False,1)]if v==0 else [(i,False,-1)for i in range(v-1)])
        for i,f,s in a:
            for j,g,t in b:
                for l,k,x in self.gauss_u(i,j,f!=g):r[l,k]+=x*(s*t)
        return [(j,k,w)for (j,k),w in r.items()if self.nonzero(w)]

def trim(z,cap):
    return z.context().from_dict({tuple(m):a for m,a in z.terms()if m[-1]<cap})
def cancel(z,k,den):
    g=z
    while k<0:
        h,r=divmod(g,den)
        if r:break
        k+=1;g=h
    return g,k

def canon(index=105,cap=6):
    U=Sphere(cap)
    b=U.b
    J,T=group(index);ns=3+len(J)
    Ctx4=Ctx.get(('x','r','q','b'))
    x,r,q,s=Ctx4.gens()
    C=(1+x)*(q*x+r);H=(x+r)*(1+q*x);D=x*(1-r)*(1-q)
    @lru_cache(None)
    def basis(p,d,i,j):
        out=defaultdict(dict)
        for pow,g,v in U.gauss(7,p,d):
            for l,k,t in U.avg(i,j):
                w=v*t/((1+2*b)*8**ns)
                A=out[g,l,k]
                for m,a in enumerate(w.coeffs()):
                    if a:A[0,0,pow,m]=a
        return {key:Ctx4.from_dict(p) for key,p in out.items()if p}
    for c,z in raw(index):
        groups=defaultdict(dict)
        for (i,j,k,p,d,u,v,m),num in z.terms():
            groups[p,d,u,v][i,j,k,m]=num
        out=defaultdict(lambda:Ctx4.constant(0))
        for key,P in groups.items():
            V=Ctx4.from_dict(P)
            for h,v in basis(*key).items():out[h]+=V*v
        for g in range(2):
            for l in range(3):
                W={k:trim(v,cap)for (j,m,k),v in out.items()if j==g and m==l and v}
                if not W:continue
                h=max(W)
                poly=sum(v*C**k*H**(h-k)for k,v in W.items())
                if not poly:continue
                a=-(ns+1)-int(l==2)
                t=-(1+h)+int(l!=0)
                P=[-1-int(l==1),a,a,t,t,0,-1-int(l==1),0,0,-ns-2,-ns-int(l==1),0]
                if (P[6]+P[10])%2:poly=-poly
                for i,d in enumerate([x,1+x,q*x+r,x+r,1+q*x,r,r-1,r-q,None,q,q-1,q+1]):
                    if d is not None:poly,P[i]=cancel(poly,P[i],d)
                P[9]+=P[2]+P[4]
                yield c,g,l,P,poly

def dump(index=105,cap=6):
    tic=perf_counter()
    with gzip.open(results/f'v20jettwin_{index}_angular.jsonl.gz','wt',encoding='utf-8')as f:
        for c,g,l,P,z in canon(index,cap):
            print(c,g,l,P,z.degrees(),len(z),round(perf_counter()-tic,2),flush=True)
            f.write(json.dumps([c,int(g),int(l),list(map(int,P)),[[list(map(int,m)),str(v)]for m,v in z.terms()]],separators=(',',':'))+'\n')
if __name__=='__main__':dump()
