"""Inverse-Laplace divided differences for the 23 two-pair RR topologies."""
from v20rhard_fold import blocks,knots,fold
from v20rhard_eval import *
@lru_cache(None)
def diff(B,u,K):
    """Inverse Laplace pole at u. Output (coefficient,ell,alpha,beta,total)."""
    other=[(v,k)for v,k in zip(B,K)if v!=u]
    assert u in B and len(K)==len(B) and min(K)>=1
    h=K[B.index(u)];out=defaultdict(Q)
    for J in product(range(h),repeat=len(other)):
        ell=h-sum(J)
        if ell<=0:continue
        w=Q(prod(factorial(k-1)for k in K),factorial(ell-1))
        V=[0,0,0]
        for (v,k),j in zip(other,J):
            a=(v&1)-(u&1);b=((v>>1)&1)-((u>>1)&1)
            assert a*b>=0 and (a or b)
            V[abs(a)+2*abs(b)-1]+=k+j
            w*=(-1)**j*comb(k+j-1,j)
            if a<0 or b<0:w*=(-1)**(k+j)
        out[ell,*V]+=w
    return [(c,*v)for v,c in out.items()if c]
def gamma_int(r,s):
    """Gamma(r+s b)/Gamma(1+s b) omitting the b^-1 pole."""
    if r>0:return Rat(prod((Poly([j,s])for j in range(1,r)),start=Poly([1])).coeffs()),0
    return 1/Rat((s*prod((Poly([j,s])for j in range(r,0)),start=Poly([1]))).coeffs()),1
def ratio(a,b,U,V,W):
    h=a+b-U-V-W
    denom=gamma_int(a,2)[0]*gamma_int(b,2)[0]
    if W:
        p,l=gamma_int(h,4)
        return p/denom,l
    p,l=gamma_int(a-U,2);q,k=gamma_int(b-V,2)
    return p*q/denom,l+k
def correction(N):
    # exp[log Gamma(1+4b)-2 log Gamma(1+2b)]
    p=[sy.S.One]
    for m in range(1,N+1):
        p.append(sum(((-1)**i*(4**i-2*2**i)*sy.zeta(i)*p[m-i]for i in range(2,m+1)),sy.S.Zero)/m)
    return p
class Folded:
    def __init__(self,e,P,gauge=4,shifted=False):
        self.e=e;self.count=Counter(e);self.masks=sorted(set(e));self.P=P
        self.B=blocks(e);self.s,_,self.h=group(e)
        self.gauge=gauge;g=ring().gens()
        assert len(P)==len(self.B)==2 and all(len(L)>=2 for L in self.B)
        F=self.F=fold(e,P,gauge,wfirst=False)
        self.active=F['active'];extra=len(self.active)==len(F['keys'])+3
        self.fused=extra and not shifted;self.shifted=extra and shifted
        if self.shifted:
            R,C,D,H,E,W,_=F['factors'];j=self.active[-1]
            v=g[j];B=C.derivative(j);A=C-v*B
            F['factors']=[R,A+v,B+v,D,H,E,W]
            F['polys']=getset(F['factors'])
        # forms R,A,B,D,H,E1,E2 or R,C,D,H,E1,E2,1+w.
        ds=[2,-4,-1,0,0,0,0]if self.fused else [2,-2,-2,-1,0,0,0]
        forms=F['factors'];assert len(forms)==7
        cells=[1,1]+[0]*len(F['keys'])+([2]if self.fused else [0]if self.shifted else [])
        H={}
        basis=forms+[g[j]for j in self.active]
        for p,s in zip(basis,ds+cells):expand(H,p,identity(1),s)
        self.D={k:exact(v)for k,v in H.items()}
        self.K=Set(self.D)
        self.units=[self.K.product([(t,1)])for t in basis]
    def expression(self,T):
        B=defaultdict(Rat);maxpole=0
        quot=lru_cache(None)(ratio)
        for ((a,b,d),v),p in T.items():
            k={i:self.count[i]+w for i,w in zip(self.masks,v[2:])}
            base=list(v[:2]);scalar=Q(1);S=[0,0,0]
            for j in self.s:
                u,=vset(j)
                if u!=self.gauge:base[self.F['legs'].index(u)]-=k[j]
                scalar*=factorial(k[j]-1)
                S[(j&3)-1]+=k[j]
            for vals in product(*(diff(L,u,tuple(k[j]for j in L))for L,u in zip(self.B,self.P))):
                U,V,W=[S[i]+sum(z[i+2]for z in vals)for i in range(3)]
                shape=[z[1]for z in vals]
                E=[-sum(z[2:])for z in vals]
                assert (self.fused or self.shifted)==bool(W)
                axes=base+[l-1 for l in shape]+[k[j]-1 for j in self.h]
                if self.fused:
                    powers=[4,-a-b+U+V+W,-d,sum(shape),*E,-W,*axes,b-V-1]
                else:powers=[4,-a+U,-b+V,-d,sum(shape),*E,*axes]+([W-1]if W else [])
                val=self.K.one
                assert len(powers)==len(self.units)
                for h,q in zip(powers,self.units):
                    if h:val=mul(val,power(q,h))
                c,s=quot(a,b,U,V,W if self.fused else 0)
                if self.shifted:c=c/factorial(W-1)
                maxpole=max(maxpole,s)
                factor=p*val[0]*scalar*prod(z[0]for z in vals)
                B[val[1]]+=c*Rat([0]*(2-s)+factor.coeffs())
        return {k:Poly(v.coeffs()[2-maxpole:])for k,v in B.items()if v},maxpole
def solve_fold(i,e,L,n,col,gauge=4,top=0,show=False,T=None,paths=None,shifted=False):
    ctx.cap=max(ctx.cap,18,top+14)
    data0=[r for r in L if r[0]==col]
    assert data0
    if T is None:T=numerator(e,data0,n,gauge)
    S=defaultdict(int);blocks0=[]
    for P in knots(e):
        O=Folded(e,P,gauge,shifted)
        E,s=O.expression(T)
        if paths is None:
            opt,c=fullorder(O.F['polys'],O.active,True,18,8)
            if not opt or opt[0]:raise NotImplementedError((i,P,opt,c))
            order=opt[3]
        else:order=tuple(paths[P])
        d=len(order);N=d+s+top
        rays=audit(O.D,E,O.active,False)if E else []
        un=[(x,y,z)for x,y,z in rays if not y and z<=0]
        if un:raise ArithmeticError((i,P,un))
        if show:print('branch',P,O.fused,len(E),order,s,flush=True)
        assert N<=8,'v20mzv is implemented through weight eight'
        V=action(O.D,vectors(E,N),order,mzv(N),N,show)
        if O.fused:
            J=correction(N)
            V=[sum(V[k]*J[t-k]for k in range(t+1))for t in range(N+1)]
        term={str(k-d-s):str(sy.expand(t))for k,t in enumerate(V)if sy.expand(t)}
        for k,t in enumerate(V):S[k-d-s]+=t
        blocks0.append(dict(knots=P,fused=O.fused,shifted=O.shifted,order=order,keys=len(E),poles_removed=s,
                         ray_count=len(rays),unregulated=un,b=term))
    return dict(i=i,e=e,n=n,c=col,gauge=gauge,records=len(data0),nonzero=sum(int(q[2][0])<=n for q in data0),
                source_monomials=len(T),branches=blocks0,b={str(k):str(sy.expand(S[k]))for k in sorted(S)if sy.expand(S[k])})
if __name__=='__main__':
    import sys
    n,col,*ids=map(int,sys.argv[1:])
    for i,e,L in data(ids):
        print(solve_fold(i,e,L,n,col,show=True),flush=True)
