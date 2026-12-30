"""Crossed-pair bubble kernels for the FFf projection."""
from v20rvjet_spin import *
from itertools import permutations
def sample(key,N):
    core,k,X,Z,A,nu,eta=key
    pair=N[-1]==3
    powers=list(core)
    if pair:powers[0]-=A
    q0=[int(pair),0,0]
    choices=[]
    for i,j,l in permutations(range(3)):
        if Z[i] or Z[j]:continue
        x,y,z=X[i],X[j],X[l]
        p,q,r=powers[2-l],powers[2-j],powers[2-i]
        a,b,c=q0[2-l],q0[2-j],q0[2-i]
        if not ((q>=0 and not b)or(r>=0 and not c)):continue
        if not (y>=0 or (r>=0 and not c)):continue
        if not (x>=0 or (q>=0 and not b)):continue
        choices.append((1-a,min(abs(q),abs(r)),(p,q,r,a,b,c,x,y,z,Z[l])))
    if choices:return min(choices)[2]
def pack():
    T=defaultdict(Poly)
    for c,E,N,raw in rows():
        if c!='FFf' or eligible(E,N) or N not in simple:continue
        connected=int(any(e>=8 for e in E+N))
        keys=list(lower(E,N,raw))
        def good(key):
            return (N[-1]==3 and key[1]==0)or sample(key,N) is not None
        assert all(good(key)for key,d,w in keys)
        for key,d,w in keys:
            T[(c,connected,N),key]+=Poly([0]*d+[w])
    return [(name,key,w)for (name,key),w in T.items() if w]

@lru_cache(None)
def packed():return pack()
def angular(a,aa,p,pp,q,qq,h,b,N):
    if a==0 and aa==0:
        w=B(h+p+pp*b,h+q+qq*b)
        return Sys(Mat([[0]]),Mat([[0]]),Mat([[w]]))
    return spherical(h,a+aa*b,q+qq*b,p+pp*b,N)
def massless(b,key,N):
    core,k,X,Z,A,nu,eta=key
    # (D,E) powers or angular massless beta function.
    p,q,r=core;p=p-A+b
    x,y,z=X
    h=1+b
    S=C(0)
    for j in range(3):
        m=-q+3*int(j==1)*b;n=-r+3*int(j==2)*b
        if (q>=0 and j!=1)or(r>=0 and j!=2):continue
        w=(h-m).gamma()*(h-n).gamma()*(m+n-h).gamma()*m.rgamma()*n.rgamma()*(2*h-m-n).rgamma()
        powers=(2*h+x+p+q+int(j!=2),2*h+y+p+r+int(j!=1),2*h+z+q+r+int(j!=0))
        i,l,t=next((i,l,t)for i,l,t in permutations(range(3))if not Z[i])
        X1,Y1,R1=powers[i],powers[l],powers[t]
        P=X1+R1-Z[l];Q0=X1+Y1-Z[t]
        Y0=gauss(X1+R1-Z[t],P,P+Q0).flip()
        delta=half**(N//2)
        S+=w*B(P,Q0)*Y0.beta(R1+delta,X1+delta,N)
    return S*h.gamma()
def mixed(b,N,choose=None,onlycount=False):
    h=1+b
    out=defaultdict(lambda:C(0))
    sums=defaultdict(lambda:defaultdict(lambda:C(0)))
    for name,key,weight in packed():
        col,connected,m=name
        if choose and not choose(name):continue
        core,k,X,Z,A,nu,eta=key
        spinpart,s=spin(b,m,A,nu,eta)
        val=spinpart*sum(c*(4+2*b)**i for i,c in enumerate(weight.coeffs()))
        if m[-1]==3 and k==0:
            if not onlycount:out[name]+=val*massless(b,key,N)
            continue
        p,q,r,a,bb,c,x,y,z,w=sample(key,m)
        for det in range(3):
            j=int(det!=0)
            A0=2+x+y-w+2-j+p
            B0=2+z+j+q+r
            M=z+j
            shift=sum(X)-w-1
            if not j:
                # T^q (1-T)^r with w and T exchanged
                if r>=0 and not c:terms=(q,bb,r,x+1,3,y+1,3)
                else:terms=(r,c,q,y+1,3,x+1,3)
            else:
                xx,yy,qq,rr,jj,kk=(x,y,q,r,bb,c)if det==1 else(y,x,r,q,c,bb)
                if yy>=0:terms=(xx+1,3,yy,qq,jj-3,rr,kk)
                else:terms=(qq,jj-3,rr,xx+1,3,yy,0)
            i,ii,t,s,ss,v,vv=terms
            for k0 in range(t+1):
                key2=(A0,5+a,B0,2+bb+c,M,1+3*j,shift,(i+k0,ii,s,ss,v,vv))
                sums[key2][name]+=val*((-1)**k0*comb(t,k0))
    if onlycount:return len(sums),len({t[-1]for t in sums})
    d=half**(N//2)
    @lru_cache(None)
    def spinfun(key):
        return angular(*key,h,b,N)
    @lru_cache(None)
    def kernel(M,mm,shift,ang):
        G=spinfun(ang)
        return folded(G,h+d,1+M+mm*b+d,5+8*b+shift,N)
    for args,T in sums.items():
        a,aa,c,cc,M,mm,shift,ang=args
        F=kernel(M,mm,shift,ang)
        x=F.beta(c+cc*b+d,a+aa*b+d,N)
        assert x.is_finite(),args
        for name,w in T.items():out[name]+=w*x
    return {c:v*norm(b)*(1+b).rgamma()for c,v in out.items()}

if __name__=='__main__':
    ctx.prec=260;b=C('.024')
    f=lambda n:n[0]=='FFf'
    print('keys',mixed(b,120,f,True),flush=True)
    for n in (116,164):
        start=time.time()
        for k,w in sorted(mixed(b,n,f).items()):print(k,w.str(22),flush=True)
        print(time.time()-start,flush=True)
