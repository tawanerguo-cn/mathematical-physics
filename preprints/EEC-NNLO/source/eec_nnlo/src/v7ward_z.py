"""Two exact pushforwards of logarithmic connections for real RR angular moments."""
from v7ward import np,beta,boundary,ROOT,json
from functools import lru_cache
from scipy.special import poch
from scipy.linalg import solve

def residues(r,lam,c=None):
    # Keys (0,i), (i,i), (i,j) give dlog(x_i), dlog(1-x_i), dlog(x_j-x_i).
    d=len(r)
    n=d*(1+int(c is not None))
    E=np.eye(n,dtype=object)
    R={(i,j):np.zeros((n,n),dtype=object) for j in range(1,d) for i in range(j+1)}
    for src in range(1+int(c is not None)):
        P=E[src*d:src*d+d]
        p0=r[0]+(0 if src else lam)
        mu=(c if src else 1)
        T=(mu+p0+sum(r[1:]))*P[0]-sum(r[j]*P[j] for j in range(1,d))-src*E[0]
        for i in range(1,d):
            k=src*d
            L=R[0,i]
            L[k]-=r[i]*(P[i]-P[0])
            L[k+i]+=-mu*P[i]+src*E[i]
            for j in range(d):
                if j==i:continue
                A=(p0*P[i]-T) if j==0 else r[j]*(P[i]-P[j])
                L[k+i]-=A
                R[(i,i) if j==0 else tuple(sorted((i,j)))][k+i]+=A
    return R

def push(fiber,base,pairs):
    """A block is the integral with an extra 1/(t-a_i).
    Root a=0,1,1/w,1/(zw) for the first pass, 0,1,1/z for the second."""
    d=len(fiber);n=len(fiber[0])
    out={key:np.kron(np.eye(d,dtype=object),val) for key,val in base.items()}
    for (i,j),letters in pairs.items():
        I=slice(i*n,(i+1)*n);J=slice(j*n,(j+1)*n)
        for key,sign in letters:
            M=out[key]
            M[I,I]+=sign*fiber[j];M[I,J]-=sign*fiber[j]
            M[J,J]+=sign*fiber[i];M[J,I]-=sign*fiber[i]
    return out

def system(ex,r,lam,c=None):
    """ex correspond to alpha,1-alpha,w,1-w,1-zw,1-w*alpha,1-zw*alpha.
    ex[0],ex[2] include 1 extra to select the 1/alpha,1/w component."""
    R=residues(r,lam,c)
    P,Q=R[0,1],R[1,1]
    g=np.zeros_like(P)
    D=R.get((1,2),g)
    H=R.get((2,2),g)
    Y=R.get((0,2),g)
    E=np.eye(len(P),dtype=object)
    a,b,u,v,t,l,j=(e*E for e in ex)
    Z=g.copy()
    # physical pullback X=1-alpha, Y=X/(1-zw*alpha)
    fiber=[a+Q+H+D,b+P+Y+D,l,j-Y-H-D]
    base=dict(w=u+D+fiber[2]+fiber[3], W=v,T=t+H,
              z=D+fiber[3],Z=Z)
    out=push(fiber,base,{(0,2):[('w',-1)],(0,3):[('w',-1),('z',-1)],
             (1,2):[('W',1),('w',-1)],(1,3):[('T',1),('w',-1),('z',-1)],
             (2,3):[('Z',1),('w',-1),('z',-1)]})
    out=push([out['w'],out['W'],out['T']],dict(z=out['z']+out['T'],Z=out['Z']),
             {(0,2):[('z',-1)],(1,2):[('Z',1),('z',-1)]})
    return out['z'],out['Z']

def initial(ex,r,lam,c=None,N=100,order=0):
    """At z=0 use independent beta sums in 1-alpha and w*alpha."""
    a,b,u,v,T,l,J=ex
    m=len(r);d=m*(1+int(c is not None))
    init=np.zeros((3,4,d))
    n=np.arange(N)
    def rising(v,j):
        if j==0:return 1.
        return np.prod((v+np.arange(j))/(1.+np.arange(j)))
    @lru_cache(None)
    def vals(pk):
        val=[]
        for cc in ([None,c] if c is not None else [None]):
            mom=boundary(r[0],lam,cc,N)
            for i in range(m):
                p=int(i!=0)-sum(r[1:])+pk
                val.append(mom*np.r_[1,np.cumprod((p+n[:-1])/(1+n[:-1]))])
        return np.array(val)
    for i in range(3):
        for j in range(4):
            dz=order-int(j==3)-int(i==2)
            if dz<0:continue
            g=int(j==2)-l
            k=np.arange(1 if g==0 else N)
            aux=np.r_[1.,np.cumprod((g+k[:-1])/(k[:-1]+1.))]
            aux*=beta(1+u+k-int(i==0)+int(j>=2)+dz,1+v-int(i==1))
            for m1 in range(dz+1):
                arr=beta((1+a+k-int(j==0)+m1)[:,None],(1+b+n-int(j==1))[None,:])
                wt=(-1)**(int(i>0)+int(j>0))*rising(-T+int(i==2),dz-m1)*(aux@arr)
                for pk in range(m1+1):
                    def mix(ell):
                        rb=(r[2]-int(ell%m==2) if m==3 else 0)
                        return rising(-rb,pk)*rising(-J+int(j==3)+rb,m1-pk)
                    init[i,j]+=np.array([mix(ell) for ell in range(d)])*(vals(pk)@wt)
    return init.ravel()

def integrate(ex,r,lam,c=None,N=100,n=80,initial_order=1):
    L,H=[np.asarray(v,dtype=float) for v in system(ex,r,lam,c)]
    # theta F=(L-z/(1-z) H) F.
    out=[]
    tot=np.zeros(len(L))
    err=0.
    Id=np.eye(len(L))
    for i in range(n):
        if i<=initial_order:
            y=initial(ex,r,lam,c,N,i)
            err=max(err,max(abs((i*Id-L)@y+H@tot))/max(abs(y)))
        else:
            y=solve(i*Id-L,-H@tot)
        tot+=y
        out.append(y)
    return np.array(out),err

def example(h):
    # i=1,j=6 row [1,0,1,-1,-1,0,0,-1] with A,V removed.
    a,b,c,M,n,v=0,0,1,-1,1,1
    R=[2*h+b+c+1,2*h-1+M,4*h+b+c+M-v+1,2*h+a+c,
       -4*h-1-a-b-c-M+v,-n,a]
    return R,[1-h,1-h,-1],3*h-5,2*h-2

if __name__=='__main__':
    args=example(6.23)
    L,H=[np.asarray(v,dtype=float) for v in system(*args)]
    print('spectrum',np.unique(np.round(np.linalg.eigvals(L),6)))
    p,err=integrate(*args)
    print('M0 residue',err,p[0,:6],p[-1,:6])

def check_direct(h,z,order):
    from scipy.special import roots_jacobi,hyp2f1,gamma
    def jac(a,b):
        x,wt=roots_jacobi(order,b-1,a-1)
        return (x+1)/2,wt*beta(a,b)/wt.sum()
    (pa,qa,pw,qw,T,L,J),r,lam,c=example(h)
    # independent direct integral over original sphere, with s15 pole included in u weight.
    # t integration uses a Gauss function at L=1-alpha+alpha*v.
    a,wa=jac(pa,qa+1)
    if z>.62:
        y,ww=jac(qw+1,-qw-T-1)
        w=(1-y)/(1-z*y)
        ww*=(1-z)**(qw+T+1)*w**(pw+qw+T+1)/(1-z*w)**T
    else:w,ww=jac(pw,qw+1)
    u,wu=jac(h-1,h);q,wq=jac(h-.5,h-.5)
    A=a[:,None];W=w[None,:]
    weight=wa[:,None]*ww[None,:]*(1-z*W)**T*(1-W*A)**L*(1-z*W*A)**J
    Z=(1-A)*z*W/(1-z*W*A)
    tt,wt=jac(2*h-2,h-1)
    s=0
    # Contract azimuth on each u shell, using a broadcast for speed.
    for v,t in zip(u,wu):
        D=Z+(1-2*Z)*v
        E=2*np.sqrt(Z*(1-Z)*v*(1-v))
        V=D[:,:,None]+E[:,:,None]*(2*q-1)
        L=1-A[:,:,None]*(1-V)
        avg=sum(b/(1-a*L) for a,b in zip(tt,wt))/wt.sum()@wq/wq.sum()
        s+=t/wu.sum()*np.sum(weight*avg)
    return s*beta(2*h-2,h-1)*gamma(lam+1)/(gamma(2*h-1)*gamma(h-1))
