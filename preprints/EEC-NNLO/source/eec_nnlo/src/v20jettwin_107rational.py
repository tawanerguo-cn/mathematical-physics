"""Initial rational integrands for the two-external-pole system."""
from v20jettwin_107ang import *
from v20jettwin_alphabet import X,h,t,U,V,decompose
import gc

class Double(Beam):
    @lru_cache(None)
    def weights(self,m,n):
        # Terms X^i Y^j (UV)^k with Gauss channel g, and an exceptional
        # factor 1/(U-V) only in channel 6.
        r=defaultdict(self.zero);r[6,0,0,0]=self.one
        for i in range(m):
            for g,k,t,v in self.beam(i,0):
                r[g if g<2 else g+2,i-k,-k-t,k]-=v
        for j in range(n):
            for g,k,t,v in self.beam(j,0):
                r[g,-k-t,j-k,k]-=v
        for i in range(m):
            for j in range(n):
                for k,g,v in self.gauss(7,i,j):
                    r[g,i-k,j-k,k]+=v*self.b/(1+8*self.b)
        return [(g,int(i),int(j),int(k),w)for (g,i,j,k),w in r.items()if self.nonzero(w)]

def canon107(cap=7):
    Bm=Double(cap);b=Bm.b
    M=Ctx.get(('X','u','v','b'))
    x,u,v,s=M.gens()
    c=1-x;w=1-u-v;y=u+v-u*v-x;z=(u-x)*(x-v);P=x*w+u*v;R=u+v-x
    H=P*R
    def bb(v):
        return M.from_dict({(0,0,0,i):a for i,a in enumerate(v.coeffs())if a})
    @lru_cache(None)
    def pair(i,j):
        out=defaultdict(lambda:M.constant(0))
        for l,k,a in Bm.avg(i,j):
            out[l]+=bb(a/((1+2*b)*8))*(u*v*c)**k*H**((3 if l==0 else 0)-k)
        return out
    @lru_cache(None)
    def beam(m,n):
        out=defaultdict(lambda:M.constant(0))
        for g,i,j,k,a in Bm.weights(m,n):
            e,f,g0=den[g]
            out[g]+=x**(i+e)*y**(j+f)*c**(g0-j)*(u*v)**k*bb(a)
        return out
    for ci,rawpoly in raw107():
        grouped=defaultdict(dict)
        for (a,d,f,m,n,i,j,k),z0 in rawpoly.terms():
            grouped[int(m),int(n),int(i),int(j)][int(a),int(d),int(f),int(k)]=z0
        ident=set((m,n)for m,n,i,j in grouped)
        den=defaultdict(lambda:[0,0,0]);beam.cache_clear()
        for m,n in ident:
            for g,i,j,k,vv in Bm.weights(m,n):
                den[g]=[max(a,d)for a,d in zip(den[g],[-i,-j,j])]
        combined=defaultdict(lambda:M.constant(0))
        for key in list(grouped):
            m,n,i,j=key
            q=M.from_dict(grouped.pop(key))
            for l,pol in pair(i,j).items():combined[m,n,l]+=q*pol
        for key,q in list(combined.items()):combined[key]=trim(q,cap)
        gc.collect()
        for l in range(3):
            for g in range(7):
                poly=sum((combined[m,n,l]*beam(m,n)[g]for m,n in ident if g in beam(m,n)and (m,n,l)in combined),M.constant(0))
                if not poly:continue
                poly=trim(poly,cap)
                a,d,k=den[g]
                # Overall angular and Gram denominators. Jacobian contains
                # (u-v)/[(1-x)(1-u)(1-v)]; include this here.
                extra=1 if l==1 else 0
                other=1 if l==2 else 0
                atoms=[x,c,y,u,v,1-u,1-v,w,u-x,x-v,P,R,u-v]
                powers=[-a,-8-k-other,-d,-3-other,-3-other,-1,-1,-1-extra,-3-extra,-3-extra,
                        -4 if l==0 else 0,-4 if l==0 else 0,1 if g!=6 else 0]
                for i,o in enumerate(atoms):
                    poly,powers[i]=cancel(poly,powers[i],o)
                yield ci,3*g+l,powers,poly

@lru_cache(None)
def factors():
    k=1-U-V
    return [decompose(w)for w in (X,1-X,U+V-U*V-X,U,V,1-U,1-V,k,U-X,X-V,X*k+U*V,U+V-X,U-V)]
def convert(powers,z):
    P=[0]*18;P[7]+=1;P[15]-=2 # h/(1+t)^2
    for n,(sign,shift)in zip(powers,factors()):
        if n:
            assert sign in (1,-1)
            if sign<0 and n%2:z=-z
            P=[x+n*y for x,y in zip(P,shift)]
    C=Ctx.get(('X','h','t','b'));x,r,q,b=C.gens()
    stages=defaultdict(dict)
    for (i,j,k,l),v in z.terms():stages[j+k][int(i),int(j+k),int(k),int(l)]=v
    m=max(stages);P[15]-=m
    Y=sum(C.from_dict(A)*(1+q)**int(m-k)for k,A in stages.items())
    for i,p in [(7,r),(13,q),(14,q-1),(15,q+1)]:Y,P[i]=cancel(Y,P[i],p)
    return P,Y
def dump107():
    tic=perf_counter()
    with gzip.open(results/'v20jettwin_107_angular.jsonl.gz','wt',encoding='utf-8')as f:
        for c,l,P,z in canon107():
            E,Y=convert(P,z)
            print(c,l,list(map(int,E)),Y.degrees(),len(Y),round(perf_counter()-tic,2),flush=True)
            f.write(json.dumps([c,0,int(l),list(map(int,E)),[[list(map(int,m)),str(v)]for m,v in Y.terms()]],separators=(',',':'))+'\n')
if __name__=='__main__':dump107()
