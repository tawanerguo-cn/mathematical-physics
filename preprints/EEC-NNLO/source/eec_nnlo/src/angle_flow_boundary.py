"""Massless F0 at a point, all real and two antennae transported separately.
The conditional antenna transformation includes its radiation Jacobian.
"""
from angle_flow import *
from primary_sub import antenna, four as generate, _coeff

def inv(a,b):
    return norm(a)*norm(b)*sq(unit(a)-unit(b))

def trace(p):
    # raw H(-g)/16, use positive invariants rather than cancellations of Es
    a,b,g,k=p.transpose(1,0,2)
    X,Y,A,B,C=inv(a,g),inv(b,g),inv(a,k),inv(b,k),inv(g,k)
    U=np.ones_like(X)
    prop=np.array([U,U,X,A,X+A+C,Y,B,Y+B+C])
    raw=np.array([inv(a,b)/2,X/2,Y/2,A/2,B/2,C/2,U*0,U])
    den,mon,M=_coeff(4)
    pro=1/(prop[den[:,0]]*prop[den[:,1]]*prop[den[:,2]]*prop[den[:,3]])
    num=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    return np.sum(pro*(M[::8]@num),axis=0)/16

def lift(p,i,k,z,g,power=3):
    x,y,ct,st=axes(p,i,k)
    o=z*ct/((1-z)*st)
    r=np.sqrt(np.sqrt(o))
    q,J=move(p,i,k,x,y,r)
    # physical map of the emitted ray, before enforcing Emax
    def proj(h):return np.einsum('bi,bi->b',g,h)[:,None]*h
    lg=g+(1/r-1)[:,None]*proj(x)+(r-1)[:,None]*proj(y)
    N=norm(p[:,i])*np.sqrt(ct/r**2+st*r**2)/norm(q[:,i])
    d=norm(lg)/norm(g)
    lg/=N[:,None]
    a=power
    rho=math.factorial(2*a-1)/math.factorial(a-1)**2*(o/(1+o)**2)**a
    w=J*rho*2*norm(q[:,i])*norm(q[:,k])/(z*(1-z))
    return q,w,lg,1/(N*N*d)

def counter(a,b,g,k,z,power):
    ag,bg,ab=inv(a,g),inv(b,g),inv(a,b)
    S=ag+bg+ab
    x=ag/S
    bt=b/(1-x)[:,None]
    at=a+g+(b-bt)
    p=np.stack([at,bt,k],axis=1)
    # B=2 bt.g/S; 1-t=ab/S exactly
    L=ab/S
    J=(1-x)**2/L
    ans=0.
    for i,l in combinations(range(3),2):
        q,w,lg,j=lift(p,i,l,z,g,power)
        u,v,h=q.transpose(1,0,2)
        s=inv(u,v)
        A=inv(u,lg)/s;B=inv(v,lg)/s
        D=L+A+B
        X=A/(L+A);Y=B/D*(L/(L+A))
        jp=L*D/(L+A)**2
        # partition by the transformed final invariants. spectator collinearity suppressed
        ans+=w*j/D**3*jp/J*antenna(X,Y)/s*Y/(X+Y)*antenna(inv(u,h),inv(v,h))
    return ans

def local4(p,z,power=3,parts=False):
    R=0.
    for i,j in combinations(range(4),2):
        q,w=push(p,i,j,z,power)
        R+=w*trace(q)
    a,b,g,k=p.transpose(1,0,2)
    G=counter(a,b,g,k,z,power)+counter(b,a,g,k,z,power)
    K=counter(a,b,k,g,z,power)+counter(b,a,k,g,z,power)
    if parts:return np.stack([R,G,K,R-G-K],axis=-1)
    return R-G-K

def integ(v,z,power=3):
    r=v[:,4]
    p,j,_=generate(v,r*r)
    return (2*r*j)*local4(p[:,:,1:],z,power)

def calc(arg):
    z,s,n,power=arg
    return net(lambda v:integ(v,z,power),5,n,s)

def run(n=14,reps=12):
    import time
    start=time.time()
    ref=json.loads((ROOT/'results/primary_match.json').read_text())['points']
    zs=[.5,.25,.75,.1,.9,.05,.95,.01,.99]
    rows=[]
    with Pool(6) as pool:
        for k,z in enumerate(zs):
            samples=pool.map(calc,[(z,198001+100*k+i,n,2+i%2) for i in range(reps)])
            a=stats(samples)
            tar=float(ref[str(z)]['F0'])
            a.update(z=z,ref=tar,pull=(a['mean']-tar)/a['se'],a2=stats(samples[::2]),a3=stats(samples[1::2]))
            rows.append(a)
            print(z,tar,a['mean'],a['se'],a['pull'],time.time()-start,flush=True)
            out=dict(rows=rows,replicates=reps,power=n,seed='198001+100*k+i',target='F0')
            (ROOT/'results/angle_flow_boundary.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
