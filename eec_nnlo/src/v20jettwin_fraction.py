"""Rational reduction of the external beam denominator for the 106 kernel."""
from v20jettwin_rational import *

class Beam(Sphere):
    @lru_cache(None)
    def shift0(self,p):
        # F(a-p,d-p;c;z) and theta F(a-p,d-p;c;z) in F, theta F/b.
        b=self.b;c=1+b;a=-3*b;d=-4*b
        F={(0,0):self.one};Z={(0,1):b}
        for _ in range(p):
            R=defaultdict(self.zero)
            for (k,j),x in F.items():
                R[k,j]+=x;R[k+1,j]-=x*d/(c-a)
            for (k,j),x in Z.items():
                R[k,j]+=x/(c-a);R[k+1,j]-=x/(c-a)
            S=defaultdict(self.zero)
            for k,x in R.items():S[k]+=x*(c+1-d-a)/(c-d)
            for (k,j),x in F.items():
                S[k,j]+=x*(a-1)/(c-d);S[k+1,j]-=x*(a-1)/(c-d)
            Z={k:(d-1)*(R[k]-S[k])for k in set(R)|set(S)}
            F=S;a-=1;d-=1
        return dict(F)
    @lru_cache(None)
    def moment(self,l,k):
        # b times the Mellin moment of the azimuthal Gauss component,
        # divided by the common scalar (1+8b) B(1+4b,1+4b).
        b=self.b
        terms=[(l,b)]if k==0 else [(l,-(l+1+4*b)),(l+1,l+2+8*b)]
        R=defaultdict(self.zero)
        for a,v in terms:
            for t,g,u in self.gauss(7,0,a):R[t,g]+=v*u/(1+8*b)
        return R
    @lru_cache(None)
    def beam(self,p,d):
        R=defaultdict(self.zero)
        for (k,j),v in self.shift0(p).items():
            for i in range(p-k+1):
                a=d+k+i
                w=(-1)**i*comb(p-k,i)*v
                # Remaining q^k (1-q)^(p-k).
                for t in range(p-k+1):
                    f=(-1)**t*comb(p-k,t)*w
                    R[j+2,k+t,a+1]-=f
                    for l in range(a):
                        for (u,g),z in self.moment(l,j).items():R[g,k+t+u,a-l]-=f*z
        return [(g,k,t,v)for (g,k,t),v in R.items()if self.nonzero(v)]

def canon106(cap=7):
    U=Beam(cap);ns=4;b=U.b
    Ctx4=Ctx.get(('x','r','q','b'))
    x,r,q,s=Ctx4.gens()
    C=(1+x)*(q*x+r);H=(x+r)*(1+q*x)
    @lru_cache(None)
    def beam(p,d):
        out=defaultdict(lambda:Ctx4.constant(0))
        for g,k,t,v in U.beam(p,d):
            z=Ctx4.from_dict({(0,0,int(k),i):a for i,a in enumerate(v.coeffs())if a})
            out[g]+=z*(q*x+r)**t*r**(5-t)
        return out
    @lru_cache(None)
    def basis(p,d,i,j):
        out={}
        for g,w in beam(p,d).items():
            for l,k,t in U.avg(i,j):
                v=t/((1+2*b)*8**ns)
                y=Ctx4.from_dict({(0,0,0,i):a for i,a in enumerate(v.coeffs())if a})
                out[g,l,k]=trim(w*y,cap)
        return out
    for c,z in raw(106):
        groups=defaultdict(dict)
        for (i,j,k,p,d,u,v,m),num in z.terms():groups[p,d,u,v][i,j,k,m]=num
        out=defaultdict(lambda:Ctx4.constant(0))
        for key,P in groups.items():
            V=Ctx4.from_dict(P)
            for h,v in basis(*key).items():out[h]+=V*v
        for g in range(4):
            for l in range(3):
                W={k:trim(v,cap)for (j,m,k),v in out.items()if j==g and m==l and v}
                if not W:continue
                h=max(W)
                poly=sum(v*C**k*H**(h-k)for k,v in W.items())
                if not poly:continue
                a=-(ns+1)-int(l==2)
                t=-(1+h)+int(l!=0)
                P=[-2-int(l==1),a,a,t,t,-5,-2-int(l==1),0,0,-ns-3,-ns-int(l==1),0]
                if (P[6]+P[10])%2:poly=-poly
                for i,d in enumerate([x,1+x,q*x+r,x+r,1+q*x,r,r-1,r-q,None,q,q-1,q+1]):
                    if d is not None:poly,P[i]=cancel(poly,P[i],d)
                P[9]+=P[2]+P[4]
                yield c,0,3*g+l,P,poly

def dump106():
    tic=perf_counter()
    with gzip.open(results/'v20jettwin_106_angular.jsonl.gz','wt',encoding='utf-8')as f:
        for c,g,l,P,z in canon106():
            print(c,g,l,P,z.degrees(),len(z),round(perf_counter()-tic,2),flush=True)
            f.write(json.dumps([c,int(g),int(l),list(map(int,P)),[[list(map(int,m)),str(v)]for m,v in z.terms()]],separators=(',',':'))+'\n')
if __name__=='__main__':dump106()
