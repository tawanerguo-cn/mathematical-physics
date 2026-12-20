"""Four-state system in t plus one beta average over w."""
from v20rb7_pair import *
from flint import acb_poly as AP

def hyper_kernels(h,pm):
    mu=2*h+1+pm
    @lru_cache(None)
    def H(p,i,y):
        if i<=0 or y<=0:
            n=-min(i,y)
            term=C(1)
            u=defaultdict(lambda:C(0))
            for k in range(n+1):
                for j in range(k+1):
                    u[j,3]+=term*comb(k,j)*(-1)**j
                term*=C((i+k)*(y+k))/((k+1)*(2*h+1+p+k))
            return {k:v for k,v in u.items()if v}
        if i>1:prev=H(p,i-1,y);r=C(i-1)
        elif y>1:prev=H(p,i,y-1);r=C(y-1)
        elif p<pm:prev=H(p+1,i,y);r=2*h+1+p
        else:return {(0,2):C(1)}
        u=defaultdict(lambda:C(0))
        for (j,k),z in prev.items():
            c=z/r
            u[j,k]+=z+j*c
            u[j-1,k]-=j*c
            if k==2:
                u[j,2]-=c
                u[j-1,2]+=(2-mu)*c
                u[j-1,3]+=(mu-1)*c
        return {k:v for k,v in u.items()if v}
    return H

def inner(nu,beta,mu,N):
    # F,G are incomplete beta integrals with integrands H,1.
    A=Mat([[-nu-1,0,1,0],[0,-nu-1,0,1],[0,0,1-mu,mu-1],[0,0,0,0]])
    Bm=Mat([[-beta-1,0,-1,0],[0,-beta-1,0,-1],[0,0,mu-2,1-mu],[0,0,0,0]])
    P=nu+beta+2
    f=g=1/(nu+1);y=C(1)
    F=f;G=g;H=y
    for j in range(1,2*N):
        y*=-half*j/(mu+j-1)
        f=(y-half*(P+j-1)*f)/(nu+1+j)
        g=(-half*(P+j-1)*g)/(nu+1+j)
        F+=f;G+=g;H+=y
    B0=Sys(A,(-A-Bm).mid(),Mat([[F],[G],[H],[1]]))
    v=B0.step(C(1)/3,C(1)/6,B0.v,2*N)
    return Sys((-A-Bm).mid(),Bm.mid(),v.mid())

def derive(h,nu,beta,mu):
    t=AP([0,1]);u=AP([1,-1])
    @lru_cache(None)
    def pol(m,j,k):
        if j:
            p=pol(m,j-1,k)
            q=pol(m+1,j-1,k)
            return [a-b for a,b in zip(p,q)]
        if not m:return [AP([int(i==k-2)])for i in range(4)]
        y=nu+m
        if k==3:
            X=[a*y for a in pol(m-1,0,k)]
            X[3]-=t**(m-1)
            return [a*(1/(y+beta+1)) for a in X]
        X=[a*(y+1-mu)+b*(mu-1)for a,b in zip(pol(m-1,0,2),pol(m-1,0,3))]
        X[2]-=t**(m-1)
        return [a*(1/(y+beta))for a in X]
    return pol

def rational(h,sigs,N):
    pm=max(p for p,i,j,y,v in sigs)
    H=hyper_kernels(h,pm)
    vm=min(v for p,i,j,y,v in sigs)
    vM=max(v for p,i,j,y,v in sigs)
    bM=max(p-j-v for p,i,j,y,v in sigs)
    bm=min(p-j-v+r for p,i,j,y,v in sigs for r,c in H(p,i,y))
    mu=2*h+1+pm
    nu=4*h+vm
    beta=-2*h-1+bm
    cheb=derive(h,nu,beta,mu)
    t=AP([0,1]);u=AP([1,-1])
    @lru_cache(None)
    def fac(m,b):return t**(vM-vm-m)*u**(bM-b)*(-1)**(vM-vm)
    @lru_cache(None)
    def red(p,i,j,y,v):
        m=v-vm;b=p-j-v
        out=[AP([])for _ in range(4)]
        for (r,k),z in H(p,i,y).items():
            X=cheb(m,b+r-bm,k)
            for n in range(4):out[n]+=X[n]*z
        factor=fac(m,b)
        return [z*factor for z in out]
    base=inner(nu,beta,mu,N)
    # z=1/t, remove the common (-t)^(vm-vM)*(1-t)^(bm-bM).
    from v20rv_fuchs import eye
    I=eye(4)
    base=Sys(base.A+I*(vM-vm+bM-bm),base.B+I*(bm-bM),base.v*half**(bM-bm))
    return base,red

def w_integral(h,base,amin,smax,N):
    F=base.euler(h+amin,h+smax-amin,N,negative=True)
    return Sys((-F.A-F.B).mid(),F.A.mid(),F.v.mid())

if __name__=='__main__':
    ctx.prec=380
    h=C('1.043')
    tab=equal_table(inputs((230,234)))
    sigs={k[:5]for k,t,z in tab}|{(2,2,1,3,1)}
    base,red=rational(h,sigs,144)
    print('basis',base.v)
    print('maxdeg',max(z.degree()for k in sigs for z in red(*k)),flush=True)
    for k in [(0,1,1,0,-1),(3,1,1,1,3),(1,-1,0,1,2),(2,2,1,3,1)]:
        y=sum(z(-1)*a for z,a in zip(red(*k),base.v.entries()))
        p,i,j,w,v=k
        from scipy.integrate import quad
        from scipy.special import hyp2f1
        f=lambda q:q**(4*1.043+v)*(2-q)**(-2*1.043-1-p+j)*hyp2f1(i,w,2*1.043+1+p,-q/(2-q))
        print(k,y.str(12),quad(f,0,1)[0],flush=True)



