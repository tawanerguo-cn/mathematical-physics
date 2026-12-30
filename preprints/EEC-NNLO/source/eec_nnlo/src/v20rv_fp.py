"""Endpoint finite parts for the 1+3 bare RV sum. Distinguish open and dimensional moments."""
from v20rv_wide import *
from v20rv_tkernel import poly_data,grouped
from v20rv_mellin import functions
from v20rv_eval import external_table,sums,table
from v20rv import norm
from v20rv_run import folder
from v20rv_boxrun import configs
from collections import defaultdict
allcols=['FFF','FFA','FAA','FFf','FAf','Fff']
def pref(b):
    h=1+b
    return (-3*arb.const_euler()*b).exp()*(C.pi()*b).cos()*(2*h).gamma()*h.gamma()**3/(h*(4*h).gamma()*(3*h).gamma())

def nonbox(b,T):
    """Direct angular integration by two internal invariants, no Mellin transform."""
    h=1+b
    eta=2*h+1
    q=3-h
    grouped=defaultdict(lambda:defaultdict(lambda:C(0)))
    for c,third,p,z,X,L,w in functions(T,b,'all'):
        k=0 if third else 2
        order=[k]+[i for i in range(3)if i!=k]
        if z==order[2]:order[1:]=order[:0:-1]
        if (not X and not L)or z==k:
            if p[order[1]]>p[order[2]]:order[1:]=order[:0:-1]
        k=tuple(p[j]for j in order),order.index(z)if (X or L)else 0,X,L
        grouped[k][c]+=w/3
    Y=[B(2*h-q+n,2*h+1) for n in range(3)]
    A2=(Y[0]+2*Y[1]+Y[2])/4
    B2=(Y[0]-2*Y[1]+Y[2])/4
    AB=(Y[2]-Y[0])/4
    @lru_cache(None)
    def gamma(n,j):return (n+b*j).gamma()
    out=defaultdict(lambda:[C(0),C(0)])
    for (p,z,X,L),weights in grouped.items():
        d=[(1-e,1+X*(z==j)) for j,e in enumerate(p)]
        def E(i=0,j=0,k=0):
            powers=[(a+u,t)for (a,t),u in zip(d,(i,j,k))]
            A=sum(a for a,t in powers);T=sum(t for a,t in powers)
            M=prod(gamma(a,t)for a,t in powers)/gamma(A-L,T)
            a,t=powers[z]
            return M/prod((A-a-r+(T-t)*b for r in range(1,L+1)),start=C(1))
        def x(i=0,j=0,k=0):return E(i,j,k)-E(i+1,j,k)
        xj=x()
        S=xj+x(2)+x(0,2)+x(0,0,2)
        U=xj-2*E(0,1,1)
        v0=((Y[0]+Y[2])*xj-(A2+B2/eta)*S+2*AB/eta*(S-2*U))/8
        v1=Y[1]*xj/4
        for c,w in weights.items():
            out[c][0]+=v0*w
            out[c][1]+=v1*w
    fac=pref(b)*(3*h).gamma()/h.gamma()**3/B(2*h,2*h)*(-b).gamma()*h.gamma()**2/(2*h).gamma()
    return {c:[v*fac for v in vals]for c,vals in out.items()}

def cross(b,N):
    """v19 external pairs, both raw and finite-part moments."""
    h=1+b
    y=2*h-3
    a=2*h+1;d=a+1;c=6*h
    A=c.gamma()*y.gamma()*(c-a).rgamma()*(c-d).rgamma()
    B1=c.gamma()*(-y).gamma()*a.rgamma()*d.rgamma()
    base=binom(b,N)
    f0=(base*series(a,d,c,N)).truncate(N)
    f1=(base*series(c-a,c-d,1+y,N)*B1).truncate(N)
    f2=(base*series(a,d,1-y,N)*A).truncate(N)
    q=projected([(b,f0),(b,P([])),(b,f2),(b+y,f1)],b,[0,0,0,-1])
    fac=pref(b)*B(2*h+2,4*h-2)/(B(2*h,2*h)*B(h,h))
    scalar=defaultdict(lambda:C(0))
    for (col,k),v in sums(h,N,external_table()).items():scalar[col]+=v
    return {c:[u*fac*v for u in q[-4:]]for c,v in scalar.items()}

def extra_box(b,N=144,taps=10,old_offset=False):
    """Convert pure endpoint powers to the log-ratio convention only for stronger branch powers."""
    den,num,rec=params(b)
    h=1+b
    out=defaultdict(lambda:[C(0),C(0)])
    scale=b.gamma()**2*(2*b).rgamma()*norm(b)
    for n,slope in [(1,6),(2,6),(2,5),(5,2)]:
        if old_offset and n!=1:continue
        for k in range(taps):
            r=b*(C(0,2*k)*C.pi()/taps).exp()/128
            t=n+slope*b+r
            v=fastbases(b,t,N)
            v1=[sum(w(t)*a for w,a in zip(row,v))/d(t)for d,row in rec]
            for i in range(3):
                s=t+int(i==0)
                L,_,R=gamma_shape(t,b,i)
                d0=d1=C(0)
                if n==5:d1=R
                elif n+int(i==2)==2:d0=L
                elif n==1:
                    X=t+2-3*h+int(i==2)
                    der=(t+(2-3*h+int(i==2))*(h+int(i!=1))/(1-(4*h-2-X)))*X/(X+4*h-1)-b
                    d0=L*(der-(1+t-4*h+int(i==2)+3)/2)
                    d1=L
                if old_offset:d0=L if i!=2 else C(0)
                W=v1 if i==0 else v
                for col in colors:
                    w=scale*r/taps*sum(num[j,i,col](s)*W[j]for j in range(5))/den(s)
                    for ix,u in enumerate([d0,d1]):out[col][ix]+=w*u*(1 if n==5 else -1)
    return out

def nonbox_mb(b,T):
    pref=(-b).gamma()*(1+b).gamma()**2*(2+2*b).rgamma()*norm(b)
    factors=[]
    for key,tt,d,poles,deg in grouped(T,b,'all'):
        factors.append((key[0],*poly_data(b,key,tt,d,poles,deg)))
    def value(t):
        out=defaultdict(lambda:defaultdict(lambda:C(0)))
        for kind,c,e,D,Q,A in factors:
            s=t+int(kind==0)
            r=s.gamma()*(s+c).gamma()*(D-s).gamma()*(s+e).rgamma()*pref/Q(s)
            for col,v in A.items():out[kind][col]+=r*v(s)
        return out
    return value

def gamma_shape(t,b,i):
    h=1+b
    p=4*h-2
    H=h+int(i!=1)
    a=2-3*h+int(i==2)
    X=t+a
    D=p-X
    weight=h if i==1 else -1 if i==2 else 1
    L=weight*H.gamma()*D.gamma()*(H+D).rgamma()*B(X,p+1)
    V=weight*(p-t).gamma()*(-D).gamma()*a.rgamma()*B(p,p+1)
    r=weight*(p-t).gamma()*H.gamma()*(p-t+H).rgamma()*B(t-p-1,p+1)
    return L,V,r
def corr_nonbox(b,T,M=17,taps=10):
    # Residues of the left power branch, plus the universal p=3b-1 coefficient.
    v=nonbox_mb(b,T)
    out=defaultdict(lambda:[C(0)]*4)
    def add(t,w,n=None,slope=None):
        h=1+b
        for i,D in v(t).items():
            L,V,_=gamma_shape(t,b,i)
            m0=-V/(3*b)
            m1=cc=log0=C(0)
            if slope!=4 and n is not None:
                X=t+2-3*h+int(i==2)
                e=n-4+int(i==2)
                if e==-1:m0-=L/(t-4*h+int(i==2)+1)
                if e==-2:
                    q=t-4*h+int(i==2)+2
                    der=(t+(2-3*h+int(i==2))*(h+int(i!=1))/(1-(4*h-2-X)))*X/(X+4*h-1)-b
                    m0-=L*(der-1)/q
                    m1-=L/q
                    cc-=6*L/q
                    log0+=L
            for c,x in D.items():
                for j,y in enumerate([m0,m1,cc,log0]):out[c][j]+=w*y*x
    for left,right in [(0,.25),(.25,.75),(.75,1.75),(1.75,3.75),(3.75,7.75),(7.75,15.75)]:
        for k in range(M):
            r,w=arb.legendre_p_root(M,k,weight=True)
            for sign in (1,-1):
                t=C('3.70',sign*((right-left)*r+right+left)/2)
                add(t,w*(right-left)/(4*C.pi()))
    for slope in [4,5,6]:
        for n in [2,3]:
            for j in range(taps):
                r=b*(C(0,2*j)*C.pi()/taps).exp()/128
                add(n+slope*b+r,-r/taps,n,slope)
    return out
if __name__=='__main__':
    ctx.prec=250
    b=C('.024');T=table()
    for f in (lambda:nonbox(b,T),lambda:corr_nonbox(b,T),lambda:cross(b,96)):
        t=time.time()
        v=f()
        print('time',time.time()-t,{c:[x.str(9)for x in L]for c,L in v.items()},flush=True)

