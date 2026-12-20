"""Local Mellin singular coefficients of the 12 Gaussian.  Integer and b jets."""
from v20backgap12_counts import *
from math import comb
def tuples(n,k):
    if n==0:
        if k==0:yield ()
        return
    if n==1:yield (k,);return
    for i in range(k+1):
        for t in tuples(n-1,k-i):yield (i,*t)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def fits(a,b):return all(x<=y for x,y in zip(a,b))
@lru_cache(64000)
def direction(pos):
    # FP_{eta/b} prod_j (S_j+(eta/b)T_j)^r_j
    res=Q(0)
    for r,s in permutations((-2,3,-1),2):
        m=-sum(q for a,b,c,q in pos if not a)
        if m<0:continue
        x=[Q(1)]+[Q(0)]*m
        for a,b,c,q in pos:
            t=b*r+c*s
            if a==0:
                if t==0:
                    assert q>0,pos
                    x=[Q(0)]*(m+1)
                    break
                x=[h*Q(t)**q for h in x]
                continue
            for i in range(abs(q)):
                if q<0:
                    x[0]/=a
                    for j in range(1,m+1):x[j]=(x[j]-t*x[j-1])/a
                else:
                    for j in range(m,0,-1):x[j]=a*x[j]+t*x[j-1]
                    x[0]*=a
        res+=x[m]
    return res/6
@cache
def shift_gamma(floor,m):
    # F(b)=b^{[floor<=0]} Gamma(floor-2b)/Gamma(1-2b)
    v=P([1]);b=P([0,1])
    for i in range(1,floor):v*=i-2*b
    if floor>0:return v
    x=[Q(-1,2)]+[Q(0)]*m
    for i in range(floor,0):
        x[0]/=i

        for j in range(1,m+1):x[j]=(x[j]+2*x[j-1])/i
    return P(x)
@cache
def binom(p,j,a):
    out=P([1])
    for h in range(j):out*=P([-p-h,a])/(h+1)
    return out
def facpoly(G):
    return tuple(sorted((tuple(map(int,m[:-1])),int(c))for m,c in G.terms()))
class Sector:
    def __init__(self,g,floor,z=4):
        self.g=g
        self.z=z
        self.floor=floor
        self.pre=int(floor<=0)
        self.n=g.V.shape[1]
        self.units=[]
        for i,q in enumerate(g.units):
            ex=[];cf=[]
            if i>=2 and not any(key[3][i-2] for key in g.tab):
                self.units.append((np.zeros((1,len(g.V)),dtype=np.int64),np.asarray([1])))
                continue
            for m,a in facpoly(q):
                ex.append((g.V@np.asarray(m)-g.d[:,i]).tolist());cf.append(a)
            self.units.append((np.array(ex),np.array(cf)))
        # Monomial exponents and labels after the toric blow-up
        N=[];M=[];W=[]
        for (c,u,v,w),p in g.tab.items():
            a=g.val[c,u,v,w]
            raw=[];cf=[]
            for m,q in p.terms():
                if m[-1]>self.n+self.pre-z:continue
                raw.append(list(map(int,m)));cf.append(q)
            if not raw:continue
            raw=np.array(raw,dtype=int)
            vec=(raw[:,:-1]@g.V.T)+a
            keep=np.flatnonzero((vec<=0).sum(1)-raw[:,-1]>=z-self.pre)
            if len(keep)==0:continue
            N.append(vec[keep]);M.extend(raw[keep,-1].tolist())
            W.extend((c,(u,v,*w),cf[j])for j in keep)
        self.M=np.array(M,dtype=np.int16);self.W=W
        self.N=np.vstack(N).astype(np.int16)if W else None
        self.ray=[(int(s),int(a),int(b))for s,(a,b) in zip(g.slp,g.V[:,:2])]

    def faces(self):
        if not self.W:return
        # Group cones by a singular subcone shared by adjacent charts.
        g=self.g
        faces=defaultdict(list)
        for row in g.cones:
            C=tuple(sorted(row.tolist()))
            det=abs(round(np.linalg.det(g.V[list(C)])))
            eligible=[i for i in C if g.low[i]<=0]
            for d in range(self.z-self.pre,len(eligible)+1):
                for J in combinations(eligible,d):
                    A=tuple(i for i in C if i not in J)
                    faces[J].append((A,det))
        valid=(self.N<=0)
        for J,adj in faces.items():
            ids=np.flatnonzero(valid[:,J].all(1)&(self.M<=len(J)+self.pre-self.z))
            if len(ids):yield J,adj,ids
class Chart:
    def __init__(self,parent,J,A,det):
        self.p=parent
        self.J=J;self.A=A
        self.det=det;self.n=len(A);self.nz=len(J)
        self.max=len(J)+parent.pre-parent.z
        self.directions=tuple(parent.ray[j]for j in J)
        self.gamma=shift_gamma(parent.floor,self.max)
        self.faces=[];self.offset=[];self.lead=[]
        for E,co in parent.units:
            lead=[];tail=[]
            for row,c in zip(E[:,J+A].tolist(),co.tolist()):
                l=tuple(row[:len(J)]);v=tuple(row[len(J):])
                if any(l):tail.append((l,v,c))
                else:lead.append((v,c))
            assert lead
            self.lead.append(tuple(sorted(lead)))
            self.faces.append(tuple(tail))
        self.nochange=tuple(i for i,f in enumerate(self.lead)if f==(((0,)*self.n,1),))
        self.opcache={}
        self.cache={}
        self.zj=(0,)*len(J);self.za=(0,)*len(A)
    def scale(self,L):
        return self.det*direction(tuple(sorted([(*q,-1)for q in self.directions]+[(*self.p.ray[k],e)for k,e in zip(self.A,L)if e])))

    def ops(self,i,p,lim):
        key=i,p,lim
        if key in self.opcache:return self.opcache[key]
        a=2 if i==0 else -3 if i==1 else 0
        terms=[t for t in self.faces[i]if fits(t[0],lim)]
        tab=[]
        if terms:
            results={(self.zj,self.za):1}
            for j in range(1,sum(lim)+1):
                B=binom(p,j,a)
                if not B:break
                nxt=Counter()
                for (x,y),c in results.items():
                    for l,v,f in terms:
                        new=plus(x,l)
                        if fits(new,lim):nxt[new,plus(y,v)]+=f*c
                if not nxt:break
                tab.extend((x,y,j,c*B)for(x,y),c in nxt.items())
                results=nxt
        self.opcache[key]=tab
        return tab
    def project(self,p,lim):
        k=p,lim
        if k in self.cache:return self.cache[k]
        top=[]
        def rec(i,rem,ex,e,v):
            if rem==self.zj:
                top.append((e+p[i:],ex,v));return
            for n in range(i,len(p)):
                for l,y,j,q in self.ops(n,p[n],rem):
                    rec(n+1,minus(rem,l),plus(ex,y),e+p[i:n]+(p[n]+j,),v*q)
        rec(0,lim,self.za,(),P([1]))
        self.cache[k]=top
        return top
    def collect(self,ids):
        q=self.p
        out=defaultdict(Q)
        Z=self.zj
        mask=self.nochange
        for j,w in zip(ids,q.N[np.ix_(ids,self.J+self.A)].tolist()):
            n=int(q.M[j]);c,p,h=q.W[j]
            e=tuple(w[self.nz:]);lim=tuple(-x for x in w[:self.nz])
            if lim==Z:
                pp=list(p)
                for i in mask:pp[i]=0
                out[c,n,tuple(pp),e]+=h
            else:

                for m,v,l in self.project(p,lim):
                    pp=list(m)
                    for i in mask:pp[i]=0
                    e1=plus(e,v)
                    for i in range(min(l.degree(),self.max-n)+1):
                        if l[i]:out[c,n+i,tuple(pp),e1]+=h*l[i]
        return {k:q for k,q in out.items()if q}
    def compress(self,src):
        raw=Counter()
        for c,n,p,ex in src:
            w=src[c,n,p,ex]
            for m in range(self.max-n+1):
                # m is combined order of the regular-axis finite-part logs.
                for l in tuples(self.n,m):
                    u=self.scale(l)
                    if not u:continue
                    for j in range(self.max-n-m+1):
                        G=self.gamma[j]*u*w
                        if not G:continue
                        for t in range(self.max-n-m-j+1):
                            raw[c,n+m+j+t-self.max,p,ex,l,t]+=G/factorial(t)
        return {k:v for k,v in raw.items()if v}
def distribution(sec):
    out=Counter();sizes=Counter();cols=Counter()
    for J,adj,ids in sec.faces():
        for A,det in adj:
            chart=Chart(sec,J,A,det)
            m=chart.collect(ids)
            if not m:continue
            y=chart.compress(m)
            for (c,j,p,e,l,t),v in y.items():
                if not v:continue
                out[len(A),j]+=1
                sizes[len(A),min(e,default=0)]+=1
                cols[c]+=1
    return dict(sorted(out.items())),dict(sorted(sizes.items())),cols
if __name__=='__main__':
    install(870)
    k,z=map(int,sys.argv[1:3]);start=time.monotonic()
    for name,f,g in data(k,sys.argv[3:]):
        sec=Sector(g,f,z)
        print(name,distribution(sec),round(time.monotonic()-start,2),flush=True)
