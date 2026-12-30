"""Finite algebraic photon-azimuth integral via a compressed Hardy shift."""
from v20cmmix_real import *
def harmonics(x,n,phase=None):
    p=np.tile(np.ravel(x),(n,1))
    p[:,6]=np.arange(n)/n if phase is None else np.angle(phase)/(2*np.pi)
    y=point(p,True)
    A,B,D=y[:,:3].T
    u,v,c,s=y[:,5:17].reshape((-1,4,3)).transpose((1,0,2))
    U=np.column_stack([np.sqrt(A),np.zeros(n),np.sqrt(u)])
    V=np.column_stack([np.zeros(n),np.sqrt(B),np.sqrt(v)*(c+1j*s)])
    e=abs(U[:,:,None]*V[:,None,:]-U[:,None,:]*V[:,:,None])**2
    E=e.sum(2)
    den=[D,D,D,E[:,2],E[:,3],E[:,4]]
    for k in [0,1]:
        Q=e[:,k,2:].sum(1)+e[:,2,3]+e[:,2,4]+e[:,3,4]
        den.extend([Q,Q])
        for j in [3,4]:
            den.append(e[:,k,2]+e[:,k,j]+e[:,2,j])
    return y[:,17],np.array(den)
def moments(Z,N):
    # Compress multiplication by t to the rational functions 1/prod(1-Z*t).
    # The Takenaka-Malmquist basis also works at coincident Z's.
    m=len(Z)
    s=np.sqrt(1-abs(Z)**2)
    c=np.zeros(m,dtype=complex)
    a=np.r_[1.+0j,np.zeros(m-1,dtype=complex)]
    for i,z in enumerate(Z):
        d=np.poly(Z[i+1:]) if i<m-1 else np.array([1.])
        h=a@((np.conj(z))**np.arange(len(a)))/np.prod(1-Z[i+1:]*np.conj(z))
        c[i]=h/s[i]

        b=a-h*d
        a=b[1:].copy()
        for j in range(len(a)-2,-1,-1):a[j]+=np.conj(z)*a[j+1]
    S=np.diag(Z.conj())
    for i in range(m):
        for j in range(i):
            S[i,j]=s[i]*s[j]*np.prod(-Z[j+1:i])
    r=c.copy();out=[]
    for k in range(N+1):
        out.append(np.vdot(c,r))
        r=S@r
    return np.array(out)
def integral(x,L=13,check=0,center=True):
    n=2*L+1
    _,P=harmonics(x,4)
    a=P.mean(1);b=(P@np.exp(-2j*np.pi*np.arange(4)/4))/4
    d=(a+np.sqrt(a*a-4*abs(b)**2))/2
    z=-b/d
    c=np.conj(z.mean())if center else 0
    z=(z-np.conj(c))/(1-z*c)
    u=np.exp(2j*np.pi*np.arange(n)/n)
    tau=(u+c)/(1+np.conj(c)*u)
    f=harmonics(x,n,tau)[0]
    F=f*np.prod(abs(1-z[:,None]*u)**2,0)*(1-abs(c)**2)/abs(1+np.conj(c)*u)**2
    v=np.fft.fft(F)/n
    mu=moments(z,L)
    V=v[:L+1]*mu
    y=V[0].real+2*V[1:].real.sum()
    diag=dict(value=y,max_z=max(abs(z)),last=abs(v[L]),condition=2*sum(abs(V))/(1+abs(y)))
    if check:
        b=harmonics(x,check)[0]
        diag.update(direct=b.mean(),scaled_error=abs(b.mean()-y)/(1+abs(y)))
    return diag
def interior(x,check=0,tiny=1e-26):
    """Unmapped full dlog integrand after exact azimuth projection."""
    x=np.asarray(x,float);u=x.copy()
    assert u.shape==(8,)
    def Q(t):return 1-t+t*t/2
    ap=Q(u[4])*Q(u[5])
    val=ref=0
    for mask in range(16):
        u[:4]=np.where(mask&(1<<np.arange(4)),x[:4],tiny)
        sign=(-1)**(4-mask.bit_count())
        f=integral(u,check=check)
        v=point(u,True)[0,19]*ap
        val+=sign*(f['value']-v)
        if check:ref+=sign*(f['direct']-v)
    return dict(value=val,direct=ref if check else None)
if __name__=='__main__':
    z=qmc.Sobol(8,scramble=True,seed=24302).random_base2(4)*.74+.13
    for row in z[:5]:print(integral(row,check=2048))
