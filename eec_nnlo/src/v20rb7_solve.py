"""The two Barnes residue series and rational contiguous shifts in theta."""
from v20rb7 import *

def master(h,lim,N):
    p,n,a,l,T=lim
    P=2*h+1+p;A=h+a;S=2*h+l;T=4*h+2+T
    U=P,C(n),1-S
    V=1-A,T
    ratio=((-A).gamma()*(P+A).gamma()*P.rgamma()*(n+A).gamma()/factorial(n-1)
           *T.gamma()*(T+A).rgamma()/B(A,S-A))
    v=[C(0)for i in range(3)]
    for alpha,r,u,d in ((C(0),1,U,V),(A,ratio,(P+A,n+A,1+A-S),(1+A,T+A))):
        term=r*half**alpha
        for i in range(3):
            z=(-half).hypgeom(list(u),list(d))*term
            if i==0:
                v[0]+=z;v[1]+=alpha*z;v[2]+=alpha**2*z
            elif i==1:
                v[1]+=z;v[2]+=(2*alpha+1)*z
            else:v[2]+=z
            term*=-half*u[0]*u[1]*u[2]/(d[0]*d[1])
            u=[q+1 for q in u]
            d=[q+1 for q in d]
    # theta=x(1-x)d/dx; theta^3 F=A3*(1-x)-B3*x.
    K=Mat([[0,1,0],[0,0,1],[0,A*(T-1),A+1-T]])
    M=Mat([[0,-1,0],[0,0,-1],[U[0]*U[1]*U[2],U[0]*U[1]+(U[0]+U[1])*U[2],sum(U)]])
    base=Sys(K,M,Mat([[z] for z in v]))
    base.v=base.step(C(1)/3,C(1)/6,base.v,2*N)
    return base

def contig(h,lim,base):
    p0,n0,a0,l0,t0=lim
    K=base.A.tolist()
    M=base.B.tolist()
    @lru_cache(None)
    def reduce(P,n,a,l,T):
        if (P,n,a,l,T)==lim:return {(0,0):C(1)}
        if P>p0:args=(P-1,n,a,l,T);r=2*h+P
        elif n>n0:args=(P,n-1,a,l,T);r=C(n-1)
        elif T<t0:args=(P,n,a,l,T+1);r=4*h+2+T
        elif l<l0:args=(P,n,a,l+1,T);r=-2*h-l
        else:args=(P,n,a-1,l,T);r=1-h-a
        out=defaultdict(lambda:C(0))
        for (j,i),v in reduce(*args).items():
            s=v/r
            out[j,i]+=v-j*s
            out[j+1,i]+=j*s
            for k in range(3):
                out[j,k]-=s*M[i][k]
                out[j+1,k]+=s*(K[i][k]+M[i][k])
        return {k:v for k,v in out.items()if not v.is_zero()}
    return reduce

def weights(tab,h,lim,base):
    eta=2*h+1
    @lru_cache(None)
    def factor(wt):
        p,I,n,a,d,T,hp,l,d0=wt
        return (mult(eta,p-I)*mult(h+l,d0-l)*h**hp*
                mult(h,a)*mult(h,d)/mult(2*h,a+d)
                /mult(2*eta+T-n,n))
    reduce=contig(h,lim,base)
    b=h-1
    W=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (wt,sig),terms in tab.items():
        p,I,n,a,d,T,*_=wt
        fac=factor(wt)
        row=W[sig,(p,n,a,a+d,T)]
        for (idx,c,k),w in terms.items():
            row[idx,c]+=w*b**k*fac
    # First expand x^m=x^offset*(1-L)^(m-offset).
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    offset=min(sig[0] for wt,sig in tab)
    for ((p,j,u,al,ext,inv),kernel),row in W.items():
        polys=defaultdict(lambda:C(0))
        for (l,i),w in reduce(*kernel).items():
            for k in range(p-offset+1):
                polys[l+k,i]+=w*((-1)**k*comb(p-offset,k))
        for (l,i),w in polys.items():
            target=G[j+l,u,al,ext,inv]
            for key,v in row.items():target[key,i]+=v*w
    return offset,G

def transfer(h,tab,N,angles=('0.5',),shift=None,debug=False):
    st=time.monotonic()
    lim=limits(tab)
    base=master(h,lim,N)
    if debug:print('master',lim,base.v,time.monotonic()-st,flush=True)
    offset,G=weights(tab,h,lim,base)
    if debug:print('weights',len(G),Counter(k[1:]for k in G),time.monotonic()-st,flush=True)
    return outer(base,G,offset,h,N,angles,shift)

def outer(base,G,offset,h,N,angles,shift=None):
    """Common three Euler transforms on columns x^offset (1-x)^(j-eta)."""
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=half**(4*N//5) if shift is None else C(shift)
    @lru_cache(None)
    def F(j,u):
        return base.wt(0,j-eta).euler(5*h-1+offset+u,2,N)
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (j,u,al,s,inv),row in G.items():
        H=h+s
        T=F(j,u).flip().wt(inv,eta-L-H+offset+al)
        U=T.euler(L+2*delta,H,N).flip()
        Z=U.euler(L+delta,4*h-1,N)
        def add(name,Q,w):
            for (key,g),v in row.items():
                out[key][name]+=pref*v*Q[g,0]*w
        fixed=[z for z in angles if z not in ('M0','M1','C_parameter')]
        for z,V in Z.values(fixed,N,True).items():
            a=C(z)
            add(z,V,a**(2*h-3)*(a*(1-a))**(h-1))
        for name,alpha,beta in (('M0',3*h-3,h),('M1',3*h-2,h),('C_parameter',3*h-2,h+1)):
            if name in angles:
                if name=='M1':
                    # alpha+beta=L, so the final Euler transform and the
                    # z integral combine into one ordinary beta functional.
                    X=(U.left(alpha+delta,beta+4*h-1+delta,N)+
                       U.flip().left(beta+4*h-1+delta,alpha+delta,N))*B(beta,4*h-1)
                else:
                    X=Z.left(alpha+delta,beta+delta,N)+Z.flip().left(beta+delta,alpha+delta,N)
                add(name,X,6 if name=='C_parameter' else 1)
    return out

if __name__=='__main__':
    import sys
    ctx.prec=240
    ids=tuple(map(int,sys.argv[1:]))or (583,)
    entries=data(ids)
    start=time.monotonic();tab=compile_table(entries)
    print('compiled',len(tab),time.monotonic()-start,flush=True)
    h=C('1.043')
    ans=transfer(h,tab,80,('0.5','M1'),'1e-10',True)
    print('total',time.monotonic()-start,ans,flush=True)
    from v20master_rr import collect,evaluate
    ref=evaluate(collect(entries),h-1,128)
    print('relative',[(k,(v['M1']/ref[k][1]-1).str(7)) for k,v in ans.items()])
