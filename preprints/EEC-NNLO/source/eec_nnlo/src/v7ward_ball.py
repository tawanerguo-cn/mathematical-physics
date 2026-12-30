"""High precision transfer after energy IBP. Midpoints only, no tail certificate."""
from v7ward_z import system,example,ROOT,json
from flint import ctx, fmpq as Q, arb as A, arb_mat as M
from functools import lru_cache
import mpmath as mp

def beta(a,b):return A(a).gamma()*A(b).gamma()/A(a+b).gamma()

def initial_ball(ex,r,lam,c,N,order):
    a,b,u,v,T,l,J=map(A,ex)
    m=len(r);d=m*2
    init=M(12*d,1)
    assert m==3 and order<=1 and l==-1 and J==0
    r=list(map(A,r));lam=A(lam);c=A(c)
    # M_c(n) by backward recurrence, discarding the final moment.
    end=max(8*N,4096)
    R=lam+r[0]+2
    tmp=A(0);src=beta(end,R)
    mom=[None]*N
    for n in reversed(range(end)):
        tmp=((n+c+1+r[0])*tmp+src)/(n+c)
        if n<N:mom[n]=tmp
        if n:src=src*(n+R)/n
    @lru_cache(None)
    def moments(block,k):
        nu=k-r[1]-r[2]
        res=[mom[0] if block else 1/(R-1)]
        fact=A(1)
        for n in range(1,N):
            fact=fact*(n-1+nu)/n
            res.append(fact*mom[n] if block else res[-1]*(n-1+nu)/(n+R-1))
        return res
    @lru_cache(None)
    def alpha_sum(i,j,shift):
        # Coefficients of the angular Mellin moments integrated over alpha,w.
        dz=order-int(j==3)-int(i==2)
        p=a+1-int(j==0)+shift;q=b+1-int(j==1)
        w=u+1-int(i==0)+int(j>=2)+dz;y=v+1-int(i==1)
        den=1+int(j==2)
        out=[A(0) for _ in range(N)]
        row=beta(p,q)*beta(w,y)
        # n,k denominators share n+k+p+q.
        inv=[1/(p+q+j0) for j0 in range(2*N+1)]
        qq=[q+n for n in range(N)]
        for k in range(N):
            bnk=row
            for n in range(N):
                out[n]+=bnk
                bnk=bnk*qq[n]*inv[n+k]
            row=row*(p+k)*(w+k)*(den+k)*inv[k]/((w+y+k)*(k+1))
        return out
    for i in range(3):
        for j in range(4):
            dz=order-int(j==3)-int(i==2)
            if dz<0:continue
            for shift in range(dz+1):
                weight=(-1)**(int(i>0)+int(j>0))*((-T+int(i==2)) if dz-shift else 1)
                wt=alpha_sum(i,j,shift)
                for pk in range(shift+1):
                    for ell in range(d):
                        rb=r[2]-int(ell%m==2)
                        cf=weight*((-rb) if pk else 1)*((-J+int(j==3)+rb) if shift-pk else 1)
                        if not cf:continue
                        k=(4*i+j)*d+ell
                        fn=moments(ell//m,pk+int(ell%m!=0))
                        init[k,0]+=cf*sum(x*y for x,y in zip(fn,wt))
    return init.mid()

def solve(N=180,n=100,h=Q(623,100),p=60):
    ctx.dps=p
    args=example(h)
    L,H=map(lambda x:M(x.tolist()),system(*args))
    m=L.nrows()
    I=M([[int(i==j) for j in range(m)] for i in range(m)])
    data=[]
    accum=M(m,1)
    residual=[]
    def norm(x):return max(abs(y) for y in x.entries())
    for i in range(n):
        if i<=1:
            y=initial_ball(*args,N,i)
            residual.append(float(norm((i*I-L)*y+H*accum)/norm(y)))
        else:
            y=(i*I-L).solve(-H*accum).mid()
        accum=(accum+y).mid()
        data.append(y)
    out={}
    center=A(0)
    # Overlapping Taylor disks, no matrix inversion after the origin.
    for z in map(A,['.01','.05','.1','.25','.5','.75','.875','.9','.95','.975','.9875','.99']):
        d=z-center
        new=M(m,1);drv=M(m,1)
        for k in range(n-1,-1,-1):
            drv=drv*d+new
            new=new*d+data[k]
        out[str(float(z))]=new[3,0].mid().str(32,radius=False)
        if z<A('.5'):continue
        data=[new.mid(),drv.mid()]
        A0=(1-z)*L-z*H;A1=-L-H
        for k in range(1,n-1):
            w=(A0*data[k]-k*(1-2*z)*data[k]+A1*data[k-1]+(k-1)*data[k-1])/((k+1)*z*(1-z))
            data.append(w.mid())
        center=z
    return dict(h=str(h),dps=p,N=N,n=n,scaled_origin_residuals=residual,master=out)


def run():
    from v7ward_z import check_direct
    primary=solve(730,200,p=82)
    secondary=solve(550,170,p=68)
    rows=[]
    for z in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
        a,b=[float(d['master'][str(z)]) for d in (primary,secondary)]
        q=[check_direct(6.23,z,i) for i in (18,30)]
        rows.append(dict(z=z,trace_free_scalar=a,secondary=b,direct=q,relative_differences=[b/a-1]+[r/a-1 for r in q]))
        print(rows[-1],flush=True)
    data=dict(primary=primary,secondary=secondary,comparisons=rows)
    (ROOT/'results/v7ward_z.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
