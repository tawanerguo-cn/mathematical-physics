"""Schwinger f terms of the mixed central pentagon in a positive rapidity chart."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backr3_mixed import *

class MixedF(Plan):
    def __init__(self,neg):
        z,r,t,w,a,c,f,p=ring().gens()[:8];S=1+z;B=1+w
        self.mode=11; self.neg=neg
        assert 2 in neg and 3 not in neg
        self.params=[(i,(a,c,f,p)[i])for i in neg]
        self.extra=[r,t,w,1+w*(1+t),B,1+t,1+r,1+S*r*(1+t)]
        self.G=G=w*(1+t)+int(0 in neg)*a
        self.H=H=w*t+int(1 in neg)*B*c
        self.B=B;self.L=L=1+f
        self.U=B*G+z*H+S*B*L
        self.P=S*G*H+(z*B*G+H)*L
        self.var=(z,S,self.U,self.P,*self.extra,*(a for _,a in self.params))
        D={}
        for q,j in zip(self.var,(1,-1,-3,2,1,1,0,0,0,-1,-2,0,*[0]*len(neg)),strict=True):
            add(D,q,Mat([[j]]))
        self.conn=D;self.X=Set(D)
        self.vectors=tuple(self.X.product([(a,1)])[1]for a in self.var)
        self.full=tuple(i for i in range(12)if any(deg(k)[i]for k in D))
        self.mpos={i:self.X.lookup.get(next((k for k in D if pp(k)==a),None))for i,a in enumerate(ring().gens())}
        self.polys=frozenset(k for k in D if len(k)>1)
        self.powers=lru_cache(None)(self._powers)
    def _powers(self,e,j,m):
        vals=[]
        for l in range(m-j+1):
            for u in range(m-j-l+1):
                z=int(e)*j+int(not e)*(m-j-l)
                b=m if e else m-l
                # (S w(1+t)+1+f) or (S w t+z(1+w)(1+f)).
                shifts=(z,l,0,0,0,int(not e)*l,l,0,b,int(e)*l,0,0,u)
                a=tuple(sum(j*k for j,k in zip(row,shifts))for row in zip(*self.vectors))
                vals.append((a,comb(m-j,l)*comb(m-j-l,u)))
        return vals

def dest(neg,c,stop):
    p=results/'v20backm2_dp'
    p.mkdir(exist_ok=True)
    return p/f'pent_{label(neg)}_{c}_{-stop}.json'

def scalar_run(M,X,stop,verbose):
    from v20jseven_forward import fast,gauge
    from v20jetF13_pack import compress
    from v20last import close
    keys=[k for k,q in X.items()if q]
    if not keys:return {}
    lo=min(next(i for i,x in enumerate(X[k].coeffs())if x)for k in keys)
    order=(6,1,2,3,0)
    N=3+len(order)+stop-lo
    Z=mzv(N);C=Z.base;D=M.conn
    t=time.perf_counter()
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        if i+1==len(order):
            L.E=eye(L.dim);L.out=zero(L.dim,1);L.outconn={}
        else:D,C=L.advance(C,Z)
        if i==0:
            A={};Psum={}
            if len(keys)>42000:
                Y=Stage(D,order[1:]);Y.advance(C,Z)
            for a in range(0,len(keys),6000):
                V=vectors({k:X.pop(k).right_shift(lo)for k in keys[a:a+6000]},N)
                for k,w in fast(V,L).items():
                    if k in A:A[k]+=w
                    else:A[k]=w
                if len(keys)>42000 and (len(A)>75000 or a+6000>=len(keys)):
                    for k,w in compress(A,Y,False).items():
                        if k in Psum:Psum[k]+=w
                        else:Psum[k]=w
                    A={}
                if verbose and a%30000==0:print('block',a,len(A),round(usage()[1]),round(time.perf_counter()-t,2),flush=True)
            A={k:w for k,w in (Psum or A).items()if w}
            del keys
        else:
            if i in (1,2) and len(A)>500:A=compress(A,L,False)
            if verbose:print('enter',j,L.n,L.dim,len(A),round(usage()[1]),flush=True)
            A=fast(A,L)if i==1 else forward(A,L)
            if i==3:A=gauge(A,L)
        if verbose:print('layer',j,N,len(A),round(usage()[1]),round(time.perf_counter()-t,2),flush=True)
        if not A:return {}
    vals=close(L,C,Z,A[()])
    return {i+stop-N:v for i,v in enumerate(vals)if v}
def main(neg,c,stop,verbose):
    fp=dest(neg,c,stop)
    if fp.exists():return
    ti=time.perf_counter()
    M=MixedF(neg)
    U=M.table(records(neg,c))
    path=search(M.polys,positive=False)
    print(neg,c,len(U),sum(map(len,U.values())),path,round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
    if neg==(2,):
        out={}
        for k,X in list(U.items()):
            for j,v in scalar_run(M,X,stop,verbose).items():out[*k,j]=v
    else:out=solve(M,U,stop,order=path,show=verbose)
    terms=[[*k,str(sp.expand(p))]for k,p in sorted(out.items())if sp.expand(p)]
    write(fp,dict(neg=neg,c=c,stop=stop,terms=terms))
    print('done',neg,c,len(terms),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
if __name__=='__main__':
    neg=tuple(map(int,sys.argv[1]));stop=int(sys.argv[2])
    for c in map(int,sys.argv[3:]):main(neg,c,stop,True)
