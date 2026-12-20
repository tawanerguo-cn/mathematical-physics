"""Angular IBP for the measured four-body tree. All angular averages
in this file carry an extra b=-epsilon, including moments with no pole.
No integrals over recoil directions remain. See v20four_uv.md."""
from collections import defaultdict,Counter
from itertools import combinations
from math import comb,prod
from functools import lru_cache
from pathlib import Path
import gzip,json
from flint import arb as R,arb_series as Jet,ctx,fmpq as Q
from v20ab_sphere import Sphere
root=Path(__file__).resolve().parents[1]
edges=list(combinations(range(4),2))
COLD=(3,12,13,14)

@lru_cache(None)
def sources():
    # Reconstruct the exchange column on its own. Compare the complete
    # unexpanded input to the 39 UV groups before substituting variables.
    from v18rv_geom import orbits
    data=json.loads((root/'data/v4b_tree.json').read_text(encoding='utf-8'))
    base=defaultdict(Q)
    for tag,d,masks,poly in data['rows']:
        c=(0,1,1,2,3)[tag]
        for (_,p,_) in orbits(tuple(masks),(0,15)).values():
            idx=[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
            den=tuple(sorted(sum(1<<p[i] for i in range(4)if m>>i&1)for m in masks))
            for power,val in poly:
                s=tuple(power[idx.index(i)] for i in range(6))
                for j in range(d+1):
                    base[den,c,j,s]+=Q(val*comb(d,j)*4**(d-j)*2**j,128)
    chk=defaultdict(Q)
    for (den,c,j,s),v in base.items():
        if c==3:
            chk[den,0,j,s]+=v
            chk[den,1,j,s]-=v/2
        else:chk[den,c,j,s]+=v
    with gzip.open(root/'results/v20_UV.jsonl.gz','rt',encoding='utf-8') as f:
        groups=[json.loads(row) for row in f]
    assert len(groups)==39
    for masks,rows in groups:
        for c,j,s,a,b in rows:
            chk[tuple(masks),c,j,tuple(map(int,s))]-=Q(a,b)
    assert not any(chk.values())
    return [(k,w) for k,w in base.items()if w]

@lru_cache(None)
def terms():
    table=defaultdict(Q)
    for (den,c,j,(a,p,q,r,s,f)),coef in sources():
        for l in range(q+1):
            for k in range(s+1):
                table[tuple(i for i in den if i not in COLD),p+l,r+k,c,j,
                      (a-den.count(3),q-l,s-k,f-den.count(12),-den.count(13),-den.count(14))]+=(
                        coef*comb(q,l)*comb(s,k)*(-1)**(l+k))
    mon={};data=defaultdict(lambda:defaultdict(list))
    for (den,i,k,c,j,m),coef in sorted(table.items()):
        if not coef:continue
        key=mon.setdefault(m,len(mon))
        data[den,i,k][c,j].append((key,int(coef.p),int(coef.q)))
    return list(mon),[(key,[(c,j,v)for (c,j),v in row.items()])for key,row in data.items()]

class Angular(Sphere):
    """An affine L=A+l.n on S^(2+2b); spatial dot product sp(l,m)."""
    def __init__(self,g,U,V):
        m=1-g-U-V
        lines={5:(1,(0,1,0),True),9:(1,(U,-1,0),True),6:(2,(0,0,1),True),10:(2,(V,0,-1),True),
               7:(3,(g,1,1),False),11:(3,(1-m,-1,-1),False)}
        super().__init__(lines,(U/2,V/2),(U**2/4,(U*V-2*g*m)/4,V**2/4),R.sqrt,R.log)
        self.b=Jet([0,1])
        self.d=2+2*self.b
        self.val={}
        self.singlecache={}
        self.rawcache={}
        self.projcache={}
    def raw(self,i,j):
        if (i,j) not in self.rawcache:
            a,b=self.mu;P,Q,W=self.vectors;d=self.d+1
            ans=a**i*b**j
            if i>=2:ans+=comb(i,2)*a**(i-2)*b**j*P/d
            if j>=2:ans+=comb(j,2)*a**i*b**(j-2)*W/d
            if i*j:ans+=i*j*a**(i-1)*b**(j-1)*Q/d
            self.rawcache[i,j]=ans*self.b
        return self.rawcache[i,j]
    def single(self,k,j):
        if (k,j) not in self.singlecache:
            self.singlecache[k,j]=self._single(k,j)
        return self.singlecache[k,j]
    def _single(self,k,j):
        A=self.origin[k];d=self.det[k];b=self.b
        if j<=0:
            n=-j
            return b*(A**n+(comb(n,2)*A**(n-2)*(A*A-d)/(self.d+1) if n>=2 else 0))
        if self.lines[k][2]:
            return (1+2*b)/(2*A) if j==1 else b*(1+2*b)/(2*A*A*(b-1))
        if j==2:return ((2-self.d)*A*self.single(k,1)+(self.d-1)*b)/d
        w=(A*A-d).sqrt()
        L=((A+w)/(A-w)).log()
        # Integration of log(t(1-t)) against a single linear denominator.
        dil=(2*w/(A+w)).polylog(2)-(-2*w/(A-w)).polylog(2)
        return Jet([0,L,2*L-dil])/(2*w)
    def pair(self,k,p,l,q):
        if not self.lines[k][2]:return self.pair(l,q,k,p)
        if (k,p,l,q) not in self.val:
            self.val[k,p,l,q]=self._pair(k,p,l,q)
        return self.val[k,p,l,q]
    def _pair(self,k,p,l,q):
        b=self.b;A=self.origin[k];B=self.origin[l];e=self.det[l]
        c=A*B-self.sp(self.lines[k][1],self.lines[l][1])
        if q>1:
            return (((2*p+q-1-self.d)*A*self.pair(k,p,l,q-1)
                     +(self.d-p-q+1)*(self.pair(k,p-1,l,q-1) if p>1 else self.single(l,q-1))
                     +(q-1)*B*(self.pair(k,p-1,l,q) if p>1 else self.single(l,q)))/((q-1)*c))
        if p>1:
            return (((p+1-self.d)*B*self.pair(k,p-1,l,1)
                    +(self.d-p)*self.single(k,p-1)+(p-1)*A*self.single(k,p)
                    -e*self.pair(k,p-1,l,2))/((p-1)*c))
        if self.lines[l][2]:
            Z=c/(2*A*B)
            return (1+2*b)*(b*Z.log()).exp()*Jet([1,0,(1-Z).polylog(2)])/c
        w=c/A
        d=(B*B-e).sqrt()
        dil=(1-w/(B+d)).polylog(2)+(1-w/(B-d)).polylog(2)
        return (1+2*b)*(-b*(e/(w*w)).log()).exp()*Jet([R(1)/2,0,dil])/c
    def projected(self,k,j,n,v):
        if n==0:return self.single(k,j)
        l=self.lines[k][1];A=self.origin[k]
        p=self.v if v else self.t
        W=self.sp(l,l)
        c=self.sp(l,p)/W
        u=self.mu[int(v)]-c*A
        S=self.sp(p,p)-c*c*W
        L=[self.single(k,j-i)for i in range(n+1)]
        ans=sum(comb(n,i)*u**(n-i)*c**i*L[i]for i in range(n+1))
        if n>=2:
            q=[L[i]-(L[i+2]-2*A*L[i+1]+A*A*L[i])/W for i in range(n-1)]
            ans+=comb(n,2)*S/self.d*sum(comb(n-2,i)*u**(n-2-i)*c**i*q[i]for i in range(n-1))
        return ans

def angular(g,A,B,m):
    V=(g,A,B,m,A+m,B+m)
    sphere=Angular(g,A,B)
    pol,rows=terms()
    values=[prod(v**t for v,t in zip(V,k)if t) for k in pol]
    ans=[[R(0) for i in range(3)] for c in range(4)]
    for (den,a,b),cs in rows:
        M=sphere.get(den,a,b)
        for c,j,u in cs:
            if j>2:continue
            s=sum(values[k]*v/q for k,v,q in u)
            for h in range(3-j):
                ans[c][j+h]+=M[h]*s
    return [Jet(t) for t in ans]

def events(z,k,t):
    den=1-z*k
    X=(1-k)/den
    C=z*X*k
    x=t*X;y=t*k;g=C*t*t
    m=(1-t)*(1-C*t)
    return x,y,g,x-g,y-g,m,t*(1-C)/den

def f(z,k,t):
    x,y,g,A,B,m,J=events(z,k,t)
    a=angular(g,A,B,m)
    b=Jet([0,1])
    fac=(1-t)*J*(x*y)**2/2
    fac*=((z*(1-z)*(x*y)**2*m).log()*b).exp()
    return [fac*p for p in a]
def col(z,k):
    x,y,g,A,B,m,J=events(z,k,R(1))
    b=Jet([0,1]);h=1+b
    T=lambda H,a,d:h*(2*H+h*(a*a+d*d)+2*b*a*d)/(a*d)
    T2=T(g,A,B);T01=T(A,g,B)+T(B,g,A)
    L=(z*(1-z)*(x*y)**2*(1-g)).log()
    F=(x*y)**2/(2*(1-z*k))*(b*L).exp()
    q=2*(1+2*b)-2*b+h*b/2
    gg=2*(1+2*b)-2*b+b*h/(2*(1+2*h))
    ll=b*(1-1/(1+2*h))
    C=[F*q*T01,F*gg*T2,F*ll*T2,Jet([0])]
    J=F*2*(1+2*b)*(1+b*b*R(2).zeta())*(b*(z*(1-g)/(1-z)).log()).exp()
    S=[2*J*T2,J*(T01-T2),Jet([0]),Jet([0])]
    return C,S

def endpoint(z,k,w):
    b=Jet([0,1])
    C,S=col(z,k)
    H=(w.log()*b).exp()
    a=f(z,k,1-w)
    # Symmetrize because the UV groups use all detector-order orbits
    # before the energy integral has been performed.
    r=(1-k)/(1-z*k)
    v=f(z,r,1-w)
    jac=(1-z)/(1-z*k)**2
    return [(p+q*jac)/2-H*(c+H*s)for p,q,c,s in zip(a,v,C,S)]

if __name__=='__main__':
    import time
    ctx.dps=66;ctx.cap=3
    z=R(1)/2;k=R(1)/3
    a,b=terms()
    print(len(a),len(b),sum(len(v)for k,cs in b for c,j,v in cs))
    print('col',col(z,k))
    for w in ('0.1','1e-3','1e-10','1e-19'):
        t0=time.monotonic()
        ans=endpoint(z,k,R(w))
        print(w,time.monotonic()-t0,[[float(q[j])for j in range(3)]for q in ans])
