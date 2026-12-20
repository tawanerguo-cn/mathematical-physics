"""A physical A2 x S_La weighted row, meromorphic continuation by exact boundary recurrence."""
from flint import acb as A, acb_mat as M, arb, ctx
from v7ward_z import system,example,ROOT,json
from functools import lru_cache
from math import prod
import mpmath as mp

def beta(a,b):return a.gamma()*b.gamma()/(a+b).gamma()

def boundary(h,m=32,step=7,terms=14):
    # K=0,1 Taylor data at z=0. The physical master has c=R=2(h-1).
    ex,r,lam,c=example(h)
    a,b,u,v,T,L,J=ex
    eta=h-1;R=c
    nodes=[m+step*i for i in range(terms+1)]
    N=nodes[-1]
    @lru_cache(None)
    def wt(key,axis):
        x=key+(3 if axis==0 else 4)*eta
        W=[A(k)**(x+terms-1)/prod(k-l for l in nodes if k!=l) for k in nodes]
        # Imposes sum W_i=1 and sum W_i*N_i^(-x-j)=0, 0<=j<terms.
        tot=sum(W)
        return [(sum(W[(i-m)//step+1:])/tot).mid() if i>=m else A(1) for i in range(N)]
    # For n large the 3F2 is near 1. Start at N and iterate backwards.
    g=A(1);su=g
    for k in range(N):
        g*=((k+eta)*(k+R))/((k+3*eta)*(k+1+R+N))
        su+=g
    tmp=beta(A(N+1),R)*su/(lam+1)
    src=beta(A(N),R)
    moment=[None]*N
    for n in reversed(range(N)):
        tmp=(((n+c+1+r[0])*tmp+src)/(n+c)).mid()
        moment[n]=tmp
        if n:src=(src*(n+R)/n).mid()
    @lru_cache(None)
    def radial(block,k):
        nu=h+k
        f=[moment[0] if block else 1/(R-1)]
        t=A(1)
        for n in range(1,N):
            t=t*(n-1+nu)/n
            f.append((t*moment[n] if block else f[-1]*(n-1+nu)/(n+R-1)).mid())
        return f

    def alpha_sum(i,j,shift,order):
        dz=order-int(j==3)-int(i==2)
        p=a+1-int(j==0)+shift;q=b+1-int(j==1)
        w=u+1-int(i==0)+int(j>=2)+dz;y=v+1-int(i==1)
        g=1+int(j==2)
        # Rich. in k: exponent q+y-g at eps=0, slope 4 eta.
        kw=wt(1-int(j==1)+4-int(i==1)-g,1)
        rows=[A(0) for _ in range(N)]
        row=beta(p,q)*beta(w,y)
        inv=[1/(p+q+j0) for j0 in range(N+m)]
        qq=[q+n for n in range(N)]
        for k in range(N):
            bnk=row*kw[k]
            for n in range(N if k<m else m):
                rows[n]+=bnk
                bnk=bnk*qq[n]*inv[n+k]
            row=(row*(p+k)*(w+k)*(g+k)*inv[k]/((w+y+k)*(k+1))).mid()
        return [x.mid() for x in rows]
    init=[]
    for order in (0,1):
        data=M(72,1)
        for i in range(3):
            for j in range(4):
                dz=order-int(j==3)-int(i==2)
                if dz<0:continue
                for shift in range(dz+1):
                    w=(-1)**(int(i>0)+int(j>0))*((-T+int(i==2)) if dz-shift else 1)
                    f=alpha_sum(i,j,shift,order)
                    for pk in range(shift+1):
                        for ell in range(6):
                            rb=-1-int(ell%3==2)
                            cf=w*((-rb) if pk else 1)*((-J+int(j==3)+rb) if shift-pk else 1)
                            if cf==0:continue
                            k=(4*i+j)*6+ell
                            d=pk+int(ell%3!=0);block=ell//3
                            # n tail exponent p+(R-1+block)-nu, slope 3 eta.
                            nw=wt(5-int(j==0)+shift-1+block-1-d,0)
                            data[k,0]+=cf*sum(x*y*z for x,y,z in zip(f,nw,radial(block,d)))
        init.append(data.mid())
    return init

def solve(h,m=32,step=7,terms=14,n=90):
    L,H=map(lambda x:M(x.tolist()),system(*example(h)))
    I=M([[int(i==j) for j in range(72)] for i in range(72)])
    data=boundary(h,m,step,terms)
    norm=lambda a:max(abs(y) for y in a.entries())
    err=max(float(norm(L*data[0])/norm(data[0])),
            float(norm((I-L)*data[1]+H*data[0])/norm(data[1])))
    accum=data[0]+data[1]
    for i in range(2,n):
        y=(i*I-L).solve(-H*accum).mid()
        accum=(accum+y).mid()
        data.append(y)
    out={}
    center=A(0)
    for key in ('.01','.05','.1','.25','.5','.75','.875','.9','.95','.975','.9875','.99'):
        z=A(key);d=z-center
        new=M(72,1);drv=M(72,1)
        for k in range(n-1,-1,-1):
            drv=drv*d+new
            new=new*d+data[k]
        out[key]=new[3,0].mid()
        if key in ('.01','.05','.1','.25'):continue
        data=[new.mid(),drv.mid()]
        P=(1-z)*L-z*H;Q=-L-H
        for k in range(1,n-1):
            w=(P*data[k]-k*(1-2*z)*data[k]+Q*data[k-1]+(k-1)*data[k-1])/((k+1)*z*(1-z))
            data.append(w.mid())
        center=z
    return err,out

def full(eps,z,scalar):
    h=1-eps
    num=12-30*eps+12*eps**2+12*eps**3-8*eps**4
    den=24-40*eps+16*eps**2
    norm=((arb.const_euler()*eps).exp()*h.gamma()/(2*h).gamma())**3/(2*h)
    norm*=beta(2*h,h)/beta(h,h)*(z*(1-z))**(h-1)
    ang=(2*h-1)/(h-1)*(2*h-1).gamma()*(h-1).gamma()/((3*h-4).gamma()*beta(2*h,h))
    return scalar*(num/den)*norm*ang*z*(1-z)**(2*h-2)

GRID=('.01','.05','.1','.25','.5','.75','.9','.95','.99')
def double_pole(z):
    with mp.workdps(45):
        z=mp.mpf(z)
        def integral(w):
            def I(n):
                if w<mp.mpf('.1'):
                    return mp.hyp2f1(n+1,1,n+2,w)/(n+1)
                return (-mp.log1p(-w)-sum(w**k/k for k in range(1,n+1)))/w**(n+1)
            return (w*(1-w))**3/(1-z*w)**4 * (I(3)/6+(I(2)-z*w*I(3))/(2*(1-z*w)))
        return mp.nstr(z*mp.mpf(3)/4*mp.quad(integral,[0,.125,.5,.9,.99,1]),25)

def sample(dps,count,rad,m,step,terms,n):
    settings=locals().copy()
    ctx.dps=dps
    out={k:{str(j):arb(0) for j in range(-4,1)} for k in GRID}
    errors=[]
    for i in range(count//2):
        e=A(0,arb.pi()*(2*i+1)/count).exp()/rad
        err,a=solve(1-e,m,step,terms,n)
        errors.append(err)
        for k in GRID:
            val=full(e,A(k),a[k])
            for j in range(-4,1):out[k][str(j)]+=2*(val/e**j).real/count
        print(count,i,err,flush=True)
    return dict(settings=settings,residuals=errors,
                laurent={k:{j:v.mid().str(25,radius=False) for j,v in r.items()} for k,r in out.items()})

def run():
    file=ROOT/'results/v7ward_laurent.json'
    ans=dict(note='A2 S_La one direction row [1,0,1,-1,-1,0,0,-1] in FAf PP. Not an IR-finite sum.',
             independent_pole={k:double_pole(k) for k in GRID})
    ans['coarse']=sample(44,16,50,26,6,12,76)
    file.write_text(json.dumps(ans,indent=2)+'\n')
    ans['fine']=sample(59,20,72,38,8,17,102)
    with mp.workdps(36):
        for k in GRID:
            c=ans['coarse']['laurent'][k];f=ans['fine']['laurent'][k]
            print(k,f)
        ans['worst_relative_change']={str(j):float(max(abs(mp.mpf(ans['coarse']['laurent'][k][str(j)])/mp.mpf(ans['fine']['laurent'][k][str(j)])-1) for k in GRID)) for j in range(-2,1)}
        ans['worst_relative_pole_difference']=float(max(abs(mp.mpf(ans['independent_pole'][k])/mp.mpf(ans['fine']['laurent'][k]['-2'])-1) for k in GRID))
    file.write_text(json.dumps(ans,indent=2)+'\n')
    print(ans['worst_relative_change'],ans['worst_relative_pole_difference'])
if __name__=='__main__':run()
