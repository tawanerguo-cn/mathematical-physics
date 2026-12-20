from v20rb7_mass12 import *
from flint import acb_poly as AP
from v20rv_fuchs import gauss
from v20rb9 import compact

REG=C("1e-28")
svar=AP([0,1])
def rising(t,k):return prod((t+j for j in range(k)),start=AP([1]))
def set12(table):
    z=[k for k,t in table if k[-1]]
    p=min(k[0]for k in z);v=min(k[1]for k in z)
    m=max(k[2]+k[1]-v-1 for k in z)
    l=max(k[3]+k[4]+1 for k in z)
    m=max(m,2);l=max(l,2)
    return p,v,m,l

def polynomial_basis(h,lim):
    p,v,m,l=lim
    P=2*h+1+p;nu=4*h+v;A=h-1;D=h-1+REG;B0=A+D
    t=svar
    den=rising(2*t+nu+2,m)*rising(t+nu+2,m)*rising(B0-2*t,l)*(-1)**l*rising(B0-t,l)
    # MB moments F/den, C/den, C for the endpoint J=1 with the same w weight.
    @lru_cache(None)
    def components(ell,n):
        if n>1:
            f,c=components(ell,n-1)
            u=2*t+n-1-B0-ell
            w=2*t+n+nu
            q=rising(t+1,n-2)
            y=den*q//rising(t+nu+2,n-2) if n>2 else den
            return (f*u//w,(c*u+y)//w)
        if not ell:return den,AP([])
        f,c=components(ell-1,1)
        r=B0+ell-1
        w=(2*t-r)*(1+r)
        return (-f*(r-t)*(nu+1+r)//w,((t+1+nu)*den-c*(r-t)*(nu+1+r))//w)
    @lru_cache(None)
    def kernel(p1,v1,n,a,d):
        r=a+d+1
        terms=[components(r,n+k)for k in range(v1-v+1)]
        scale=rising(P+t,p1-p)*rising(A-t,a+1)*(mult(D,d)/mult(P,p1-p))
        div=rising(B0-t,r)
        return [sum((q[i]*((-1)**k*comb(v1-v,k))for k,q in enumerate(terms)),AP([]))*scale//div for i in (0,1)]
    return den,kernel

def coeffs(h,lim):
    # C0/C1 and F0/F1 for Q0(theta)F=xi Q1(theta)F+xi R1(theta)C.
    p,v,m,l=lim;P=2*h+1+p;nu=4*h+v;A=h-1;B0=2*A+REG
    t=svar
    w=t+1
    g0=(2*t+nu+m)*(2*t+nu+1+m)*(t+nu+1+m)*(2*t-B0)*(2*t-B0-1)*(B0-t)
    g1=(2*w-B0-l)*(2*w-B0-1-l)*(B0+l-w)
    F0=t*(t-A)*g0
    F1=(t+P)*(t+1)*(2*t+1-B0)*(2*t+2-B0)*(w+nu+1)*g1
    q=(2*t+nu+2)*(t+1)-(t+1)*(2*t+2-B0)
    R1=-(t+P)*q*(w+nu+1)*g1
    C0=t*(t-A)*g0//(B0-t)
    C1=-(t+P)*(t+1)*(2*w+nu)*(2*w+nu+1)*g1
    return F0,F1,R1,C0,C1

def systems(h,lim,N):
    global REG
    REG=C("1e-25" if N<170 else "1e-31")
    p,v,m,l=lim
    P=2*h+1+p;nu=4*h+v;A=h-1;D=h-1+REG;S=A+D
    den,kernel=polynomial_basis(h,lim)
    F0,F1,R1,C0,C1=coeffs(h,lim)
    assert F0.degree()==F1.degree()==8 and C0.degree()==C1.degree()==7
    assert R1.degree()<=6
    L=Mat(15,15);R1m=Mat(15,15)
    for i in range(15):
        if i not in (7,14):L[i,i+1]=1;R1m[i,i+1]=-1
    for row,z,q,k in ((7,F0,F1,0),(14,C0,C1,8)):
        for j in range(z.degree()):
            L[row,k+j]=-z[j]/z[z.degree()]
            R1m[row,k+j]=q[j]/z[z.degree()]
    for j in range(7):R1m[7,j+8]=R1[j]/F0[8]
    c0=B(A,D)*B(C(1),nu+1)
    cA=(-A).gamma()*(P+A).gamma()*P.rgamma()*B(1+A,nu+1)
    fA=cA*gauss(1,-A,D+1).beta(1+A,nu+1,N)/(D*B(1+A,nu+1))
    sums=[C(0) for _ in range(15)]
    for e,f,c in ((C(0),c0/S,c0),(A,fA,cA)):
        f=f*half**e/den(e)
        c=c*half**e/den(e)
        for j in range(2*N):
            s=e+j
            u=f;v=c
            for i in range(8):
                sums[i]+=u;u*=s
                if i<7:sums[i+8]+=v;v*=s
            f=(-half*(F1(s)*f+R1(s)*c)/F0(s+1)).mid()
            c=(-half*C1(s)*c/C0(s+1)).mid()
    F=Sys(L.mid(),R1m.mid(),Mat([[v.mid()]for v in sums]))
    F.v=F.step(C(1)/3,C(1)/6,F.v,2*N)
    return F,kernel

def shifts(F,N):
    A=F.A;M=F.B;d=15
    ans=[]
    for row in (0,8):
        x=Mat([[int(j==row)for j in range(d)]])
        data=[[x]]
        for j in range(N):
            prev=data[-1]
            out=[0*x]*(len(prev)+1)
            for k,c in enumerate(prev):
                out[k]+=c*(-M)-k*c
                out[k+1]+=c*(A+M)+k*c
            data.append(out)
        ans.append(data)
    def weight(polys):
        out=defaultdict(lambda:0*x)
        for pol,rows in zip(polys,ans):
            for j,c in enumerate(pol.coeffs()):
                for k,u in enumerate(rows[j]):
                    out[k]+=u*c
        return dict(out)
    return weight

def project12(h,table,N):
    lim=set12(table)
    base,kernel=systems(h,lim,N)
    shift=shifts(base,24)
    marks={k for k,t in table if k[-1]}
    h0=2*h+1
    Y=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,(x,q,al,s,t,hp)),terms in table.items():
        if not k[-1]:continue
        fac=mult(h0,k[0])*h**hp/B(h,h)
        for (idx,col,r),w in terms.items():
            Y[k,x+q,al-q,s,t][idx,col]+=fac*w*(h-1)**r
    @lru_cache(None)
    def columns(k):
        weights=shift(kernel(*k[:-1]))
        return [(j-k[0],i,w)for j,row in weights.items()for i,w in enumerate(row.entries())if not w.is_zero()]
    offset=min(k[1]for k in Y)
    M=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,x,al,s,t),row in Y.items():
        for j,i,w in columns(k):
            for a in range(x-offset+1):
                for m in range(t+1):
                    c=w*comb(x-offset,a)*comb(t,m)*(-1)**(a+m)
                    for key,r in row.items():M[j+a,0,al+m,s,0][key,i]+=c*r
    return base,M,offset

if __name__=='__main__':
    ctx.prec=425
    tab=compile12(inputs((133,)))
    lim=set12(tab);h=C('1.043')
    print(lim)
    F0,F1,R1,C0,C1=coeffs(h,lim)
    print([p.degree()for p in (F0,F1,R1,C0,C1)])
    den,kernel=polynomial_basis(h,lim)
    print(den.degree(),[v.degree()for v in kernel(*list(k[:-1]for k,t in tab if k[-1])[0])])
    F=systems(h,lim,130)
    ans=project12(h,tab,153)
    print('projection',len(ans[1]),ans[2],flush=True)
