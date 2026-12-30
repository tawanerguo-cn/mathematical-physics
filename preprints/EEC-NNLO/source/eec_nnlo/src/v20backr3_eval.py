"""Remaining angular dlog systems. Take the constant in the rapidity shift at z last."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_scalar import *
from v20backr3_shapes import search
from v20rayaudit import audit
from v20rayform import ring,add,Set,deg,zero,Mat,coefficients,Stage,vectors,eye,pp
from v20raypush import forward
from v20rvjet_rat import reg
from v20mzv import MZV
import sympy as sp
from pathlib import Path

@lru_cache(None)
def diff(N,m,i):
    u=prod((P([N-2-h,-3])for h in range(i)),start=P([1]))
    v=prod((P([1-N-h,2])for h in range(m-i)),start=P([1]))
    return u*v*((-1)**m*comb(m,i))
def groups(ix):
    J=defaultdict(list)
    for k,q in data(ix):J[tuple(j for j,t in enumerate(k[-4:])if t<0)].append((k,q))
    return J

class Plan:
    def __init__(self,mode,neg):
        C=ring();o=C.constant(1);O=C.constant(0)
        z,r,t,w,a,c,f,p=C.gens()[:8];S=1+z
        self.mode=mode;self.neg=neg
        var=(a,c,f,p)
        self.params=[(i,var[i])for i in neg]
        a,c,f,p=[x if i in neg else O for i,x in enumerate(var)]
        g=a+p;h=c+p;l=1+f
        extra=[];bextra=[]
        if mode==7:
            extra=[t,1+t,z+S*t]
            bextra=[1,-1,0]
        elif mode==21:
            g+=w;h+=w
            extra=[w,1+w]
            bextra=[0,0]
        elif mode==9:
            g+=w+t;h+=t
            extra=[t,w+t,w]
            bextra=[1,-1,0]
        elif mode==11:
            g+=w+t;h+=t
            extra=[r,t,w,w+t,1+r,w+S*(w+t)*r*(1+t)]
            bextra=[1,1,0,-1,-2,0]
        else:assert mode==0
        self.extra=extra
        self.G,self.H,self.L=g,h,l
        self.U=g+z*h+S*l
        self.P=S*g*h+(z*g+h)*l
        D={}
        for A,s in [(z,1),(S,-1),(self.U,-3),(self.P,2),*zip(extra,bextra),*((a,0)for i,a in self.params)]:
            add(D,A,Mat([[s]]))
        self.conn=D
        self.X=Set(D)
        self.var=(z,S,self.U,self.P,*self.extra,*(a for _,a in self.params))
        self.vectors=tuple(self.X.product([(a,1)])[1]for a in self.var)
        self.full=tuple(i for i in range(12)if any(deg(k)[i]for k in D))
        self.mpos={i:self.X.lookup.get(next((f for f in D if pp(f)==a),None))for i,a in enumerate(C.gens())}
        self.polys=frozenset(k for k in D if len(k)>1)
        self.powers=lru_cache(None)(self._powers)

    def _powers(self,e,j,m):
        z=ring().gens()[0];S=1+z
        a=S*self.G+self.L if e else S*self.H+z*self.L
        vals=[]
        for T,c in (a**(m-j)).terms():
            C=[0]*self.X.n
            for i,d in enumerate(T):
                if d:C[self.mpos[i]]+=int(d)
            if e:C[self.mpos[0]]+=j
            vals.append((tuple(C),int(c)))
        return vals
    def table(self,items):
        T=defaultdict(lambda:defaultdict(P))
        for (c,n,z,s,t,N,d,e,f,p),q in items:
            v=(d,e,f,p)
            assert len(t)==len(self.extra)
            assert not (d and e)and f<=0 and p<=0
            m=max(d,e,0)
            for j in range(m+1):
                coef=(q*diff(N,m,j)).truncate(10)
                if not coef:continue
                k=(z,s,N-2-j,1-N-(m-j),*t,*(-v[i]-1 for i,_ in self.params))
                base=[0]*self.X.n
                for a,u in zip(k,self.vectors,strict=True):
                    if a:
                        for i,num in enumerate(u):
                            if num:base[i]+=a*num
                for I,b0 in self.powers(e>0,j,m):
                    T[c,n][addv(base,I)]+=coef*b0
        return {k:{u:q for u,q in t.items()if q} for k,t in T.items()}

@lru_cache(None)
def mzv(n):return MZV(n)

def solve(P0,T,stop=0,order=None,show=False):
    shape=search(P0.polys)if order is None else order
    if not shape:raise ValueError(P0.mode,P0.neg)
    alt,_,order,_,flag=shape
    assert order[-1]==0 and not set(P0.full)-set(order)
    assert alt in (0,1)
    keys=set().union(*(j.keys()for j in T.values()))
    if not keys:return {}
    V=audit(P0.conn,keys,list(order),False)
    bad=[(v,s,m)for v,s,m in V if not s and m<=0 and not v[-1]]
    assert not bad,(P0.mode,P0.neg,bad[:4])
    lo=min(next(i for i,x in enumerate(q.coeffs())if x)for j in T.values()for q in j.values())
    N=3+len(order)+stop-lo
    if N<0:return {}
    Z=mzv(N)
    C=Z.base;D=P0.conn
    T={k:vectors({a:w.right_shift(lo)for a,w in q.items()},N)for k,q in T.items()}
    for i,j in enumerate(order):
        layer=Stage(D,order[i:])
        if i+1==len(order)and alt:
            layer.E=eye(layer.dim);layer.out=zero(layer.dim,1);layer.outconn={}
            D={}
        else:D,C=layer.advance(C,Z)
        T={k:forward(q,layer)for k,q in T.items()if q}
        if show:print(i,j,C.nrows(),N,sum(map(len,T.values())),round(usage()[1]),flush=True)
    assert not D
    out={}
    for (c,n),q in T.items():
        if not q:continue
        assert set(q)=={()}
        if alt:
            from v20last import close
            coeff=close(layer,C,Z,q[()])
        else:coeff=coefficients(q[()],C,Z,N)
        for i,p in enumerate(coeff):
            if p:out[c,n,i+stop-N]=sp.expand(p)
    P0.powers.cache_clear()
    return out

def resultkey(ix):return results/'v20backr3_eval'/f'{ix:02}.json'
def run(indices,show=False,stop=0):
    ti=time.perf_counter()
    for ix in indices:
        path=resultkey(ix)
        if path.exists()and read(path)['stop']>=stop:continue
        A=defaultdict(int)
        for neg,I in sorted(groups(ix).items()):
            P0=Plan(kind(ix),neg)
            T=P0.table(I)
            if show:print('mode',ix,neg,len(I),search(P0.polys),flush=True)
            for k,p in solve(P0,T,stop,show=show).items():A[k]+=p
        terms=[[*k,str(sp.expand(p))]for k,p in sorted(A.items())if sp.expand(p)]
        write(path,dict(ix=ix,stop=stop,terms=terms))
        print(ix,len(terms),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
def norm(mixed):
    # e^(-3 gamma b) cos(pi b)/(2h Gamma(h)), with the angular Gamma.
    A=(-1,-2)if mixed else(-1,-2,1,1)
    B=(2,-2)if mixed else(2,-2,2)
    G=reg(tuple(sum(a**j for a in A)-sum(a**j for a in B)for j in range(2,7)))
    return [sp.expand(sum(G[k]*(-1)**(i-k)for k in range(i+1))/2)for i in range(len(G))]
def sumup(indices,stop=0):
    T=defaultdict(int)
    for ix in indices:
        row=read(resultkey(ix))
        assert row['stop']>=stop
        for c,n,j,p in row['terms']:T[ix==11,c,n,j]+=sp.sympify(p)
    out=defaultdict(int)
    for (mixed,c,n,j),p in T.items():
        if not p:continue
        G=norm(mixed)
        for i in range(stop-j+1):out[colors[c],n,j+i]+=G[i]*p
    return [[*k,str(sp.expand(q))]for k,q in sorted(out.items())if sp.expand(q)]
if __name__=='__main__':
    j=list(map(int,sys.argv[2:]))or [6,7,8,12,*range(16,23)]
    run(j,'debug' in sys.argv)
    print(sumup(j))
