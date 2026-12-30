"""Fixed angle virtual remainder: regulator R^a. Pair azimuth before subtraction."""
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import spence,roots_legendre
import subprocess,time,json,sys
root=Path(__file__).resolve().parents[1]
work=root/'build/v20virt'
edges=list(combinations(range(4),2))
pairs=np.array([(i,j)for i,j in edges])
Z=np.pi**2/6
def idx(i,j):
    return edges.index((min(i,j),max(i,j)))
def Rlog(s):
    inv=4*np.sum(1/s,axis=-1)
    for i in range(4):
        for j,k in edges:
            if i not in (j,k):inv+=s[...,idx(j,k)]/(s[...,idx(i,j)]*s[...,idx(i,k)])
    return np.log(2/inv)
def run(e,quad=False):
    p=work/('quad.exe' if quad is True else 'extended.exe')
    data=''.join(' '.join('%.18g'%x for x in v)+'\n' for v in e.reshape(-1,6))
    raw=subprocess.check_output([str(p)]+(['fff'] if quad=='fff' else []),input=data,text=True,cwd=work)
    values=np.fromstring(raw,sep=' ').reshape(e.shape)
    if not np.isfinite(values).all():raise ArithmeticError(e[~np.isfinite(values).all(axis=-1)][:4])
    return values
def hard(h,a,b):
    l,m,n=np.log(h),np.log(a),np.log(b)
    ah,bh,ab=a+h,b+h,a+b
    X,Y,W=spence(a)+spence(b)+m*n-Z,spence(b)+spence(h)+n*l-Z,spence(h)+spence(a)+m*l-Z
    t=a/b+b/a+2*h/(a*b)
    v=(-4+7*Z-X-(m*m+n*n)/2)*t+1
    r=(-4+7*Z/2-W-Y-l*l/2)*t+2*h/ab+2*l*(2*h/ab+h*h/ab**2)
    for x,y,L,xc,yc,q in ((a,b,m,bh,ah,W),(b,a,n,ah,bh,Y)):
        v+=(h+y)/(2*x)-x/(2*yc)+L*(2-x*y/(2*xc**2)+2*(x-y)/xc)
        r+=-(h+y)/(2*x)+h/(2*yc)+L/2*(h*x/xc**2+(4*h+x)/xc)+q*(2*h+x)/y
    return t,(2*r/t+l*l+Z),(v-r)/t+(m*m+n*n-l*l+Z)/2
def colors(fn):
    a=fn(1.,0.,0.);c=fn(0.,1.,0.);f=fn(0.,0.,1.)
    return np.stack([a,fn(1.,1.,0.)-a-c,c,fn(1.,0.,1.)-a-f,fn(0.,1.,1.)-c-f,f],axis=-1)
qv=6.5-6*Z;gv=67/9-6*Z;pv=-23/9
def soft(ev,r):
    # leg 2 soft, evaluate at the limiting geometry, log r whose scale is carried in s_2i.
    i,j,k=0,1,3
    def s(i,j):return ev[...,idx(i,j)]
    acc=0
    for i,j,k in [(0,1,3),(0,3,1),(1,3,0)]:
        h,a,b=s(i,j),s(i,k),s(j,k)
        tree,c,d=hard(h,a,b)
        for m,n in [(i,j),(i,k),(j,k)]:
            v=s(m,n);u=s(m,2);w=s(n,2)
            J=3*Z-(np.log(u/v)+r)*(np.log(w/v)+r)
            def term(F,N,f):
                return (N if k in (m,n) else 2*F-N)*(F*(c+2*qv)+N*(d+2*gv+J)+f*2*pv)
            acc=acc+colors(term)*(v*tree/(2*u*w))[...,None]
    return acc
def col(h,a,b,x,lt):
    L=np.log(x);M=np.log1p(-x)
    o=-spence(x)-L*L/2
    r=-spence(1-x)-M*M/2
    X=x*(1-x)
    def term(h,a,b,g):
        tree,c,d=hard(h,a,b)
        lh,la,lb=np.log(h),np.log(a),np.log(b)
        def val(F,N,f):
            wg=F*(c+2*qv)+N*(d+2*gv)+f*2*pv
            if g:
                wd=F*(c+4*qv)+N*d
                ug=N*(la+lb)/2
                P=L+M
                kg=N*(1/X-2+X)*(wg+ug*P+N*(3*Z+L*M-P*lt))+N*(N-2*f)/6
                beta=(11*N-4*f)/3
                kp=f*(1-2*X)*(wd+ug*P+(2*F-N)*4*Z+N*(o+r+(L*L+M*M)/2-P*lt)
                      +(3*F-beta)*(lt-2)+N-2*F+(N+4*f)/9)
                return (kg+kp)*tree
            v=(2*F-N)*lh+N*la
            def quark(x,y,L,M,o,r):
                p=2/y-1-x
                return (p*(F*wg+v*((F-N/2)*L+N*M/2)+F*N*(4*Z+r+M*M/2-M*lt)
                         +F*(2*F-N)*(o+L*L/2-L*lt))+F*(N-F))
            return (quark(x,1-x,L,M,o,r)+quark(1-x,x,M,L,r,o))*tree/2
        return colors(val)
    return term(h,a,b,True)+term(a,b,h,False)+term(b,a,h,False)
def quadrature(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2

def angular_data(z,part,x,y,r,az,mode):
    """Explicit limiting geometries, with X^2 and/or Y^2 factored off the small edges."""
    X=0*x if mode in ('soft','corner')else x
    Y=0*y if mode in ('col','corner','colraw')else y
    t0=np.sqrt(z)/(1+np.sqrt(1-z));eta=(1+t0)/2
    xi=eta/t0
    disk=min(.78,(xi-1)*.85)
    c=np.cos(az)
    if part<4:
        # 0,1 = two disks. 2,3 complement in R/t < xi.
        if part<2:
            rho=disk*Y
            rr=disk+0*r
        else:
            lim=np.sqrt(xi*xi-1+c*c)-c
            hi=np.where(c < -1/np.sqrt(1+xi**2),np.minimum(lim,-1/np.minimum(-.01,c)),lim)
            rho=disk+Y*(hi-disk)
            rr=rho
        t=t0*X
        R2=1+rho*rho+2*rho*c
        den=(1+t*t*R2)*(1+t*t)
        u=t0**2*rr**2/den
        v=t0**2*(4+rho*rho+4*rho*c)/den
        w=2*t0**2*(disk**2 if part<2 else rho*(hi-disk)*Y)/(1+t*t*R2)**2
        m0=4*(1-z)/z*(t0/(1-t*t))**2
        m=X*X*m0
        if part%2:u,v=v,u
        pair=(part%2,2)
    else:
        # R/t>=xi. Radial variable R and collinear t.
        R=eta*X if part==4 else eta+(1-eta)*X
        a=t0 if part==5 else t0*X
        t=a*Y
        den=(1+t*t)*(1+R*R)
        Q=eta if part==4 else R
        u=((Q-t0*Y)**2+2*Q*t0*Y*(1-c))/den
        v=((Q-t0*Y)**2+2*Q*t0*Y*(1+c))/den
        w=(eta**2 if part==4 else R*X*(1-eta))/(1+R*R)**2*2
        m0=4*(1-z)/z*(t0/(1-t*t))**2
        m=a*a*Y*Y*m0/t0**2
        pair=(2,3)
    disc=np.sqrt((1-r)**2+4*r*(1-z+z*m))
    p=2*(1-m)/(1+r+disc);q=p*r;h=z*p*q;A=p-h;B=q-h
    w=w*2*(p*q)**2*p/disc*2*m0*(1+t*t)/(1-t*t)
    i,j=pair
    soft=mode in ('soft','corner')
    column=mode in ('col','corner','colraw')
    if part<2:
        if part==0 and not column:u=u*Y*Y
        if part==1 and not column:v=v*Y*Y
    if part>=4 and not column:m0=m0*Y*Y
    if not soft and part<5:
        u=u*X*X;v=v*X*X;m0=m0*X*X;w=w*X**4
    if not column and (part<2 or part>=4):w=w*Y*Y
    ev=np.stack(np.broadcast_arrays(h,A*u,A*(1-(0 if soft or (column and i==0) else u)),
                    B*v,B*(1-(0 if soft or (column and i==1) else v)),m0),axis=-1)
    def e(i,j):return ev[...,idx(i,j)]
    if mode in ('hard','colraw'):
        return ev,w
    if mode=='soft':
        D=0
        for k,l in [(0,1),(1,3),(0,3)]:
            D=D+e(k,l)/(e(k,2)*e(l,2))
        return np.log(2/D),lambda a:w[...,None]*soft_fn(ev,2*a)
    if mode=='corner':
        xq=i if i!=2 else j
        u,v=[k for k in [0,1,3] if k!=xq]
        lin=e(2,u)/e(xq,u)
        den=e(xq,2)
        def val(a,b):
            acc=0
            for p,q,g in [(u,v,xq),(u,xq,v),(v,xq,u)]:
                tree,c1,c2=hard(e(p,q),e(p,g),e(q,g))
                for m in [u,v]:
                    L=3*Z-(np.log(den/e(xq,m))+2*a+2*b)*(np.log(lin)+2*a)
                    def term(F,N,f):
                        return (N if g in (xq,m) else 2*F-N)*(F*(c1+2*qv)+N*(c2+2*gv+L)+f*2*pv)
                    acc=acc+colors(term)*(tree*w/(2*den*lin))[...,None]
            return acc
        return np.log(den*lin),val
    if mode=='col':
        k,l=[a for a in range(4) if a not in pair]
        H=e(k,l);a=e(i,k)+e(j,k);b=e(i,l)+e(j,l)
        frac=e(i,k)/a
        den=e(i,j)
        return np.log(den*frac*(1-frac)),lambda y:(w/den)[...,None]*col(H,a,b,frac,np.log(den)+2*y)
    raise ValueError(mode)
soft_fn=soft
def finite4(z,n=4,m=2,quad=False):
    grid,w=quadrature(n)
    az=np.pi*(np.arange(2*m)+.5)/(2*m)
    x,y,r,az=np.meshgrid(grid,grid,grid,az,indexing='ij')
    wx=w[:,None,None,None]*w[None,:,None,None]*w[None,None,:,None]/(2*m*x*y)
    L=np.log(x);M=np.log(y)
    ans=[]
    for part in range(6):
        tic=time.perf_counter()
        def geom(mode):return angular_data(z,part,x,y,r,az,mode)
        ev,u=geom('hard')
        H=run(ev,quad)*u[...,None]
        px=part<5;py=part<2 or part>=4
        X=Y=O=Ex=Ey=Eo=0
        if px:
            s,a=geom('soft')
            X=a(L)
            q=s[...,None]/4
            t=a(0);p=a(1);d=a(-1)
            Ex=q*(t-q*(p-d)/4+q*q*((p+d)/2-t)/3)
        if py:
            s,a=geom('col')
            Y=a(M)
            q=s[...,None]/2
            t=a(0);p=a(1)
            Ey=q*(t-q*(p-t)/2)
        if px and py:
            s,a=geom('corner')
            O=a(L,M)
            t=a(0,0);p=a(1,0);q=a(-1,0);w1=a(0,1)
            r0=(p-q)/2;r1=w1-t;r2=(p+q)/2-t;r3=a(1,1)-p-w1+t
            l=s[...,None]
            Eo=(l*l/8)*(t/2-l/6*(r0/4+r1/2)+l*l/24*(r2/8+r3/8))
            U=(s+2*M)[...,None]/4
            Ex=Ex-U*(t+M[...,None]*r1-U*(r0+M[...,None]*r3)/2+U*U*r2/3)
            U=(s+4*L)[...,None]/2
            Ey=Ey-U*(t+L[...,None]*r0+L[...,None]**2*r2-U*(r1+L[...,None]*r3)/2)
        term=H-X-Y+O
        def reduce(k):
            return np.sum(wx[...,None]*k,axis=(0,1,2,3))
        line=reduce(term)+reduce(Ex*x[...,None])+reduce(Ey*y[...,None])+reduce(Eo*(x*y)[...,None])
        print(part,np.round(line,5),time.perf_counter()-tic,flush=True)
        ans.append(line)
    return np.array(ans)


@lru_cache(None)
def soft_universal(n=92):
    # w>=0, azimuth in [0,pi]. Integrable log at (0,0).
    t,q=quadrature(n);r=t**4
    a=36*r[:,None]
    h=np.pi*r[None,:]
    D=2*(np.sinh(a/2)**2+np.sin(h/2)**2)
    d=np.log(D/(D+.5*np.cos(h)))
    W=2*36*np.outer(4*t**3*q,4*t**3*q)
    return np.array([(W*val).sum() for val in (d,d*d,d**3,d*a*a)])
def soft_ct(h,a,b,sm):
    t,c,d=hard(h,a,b)
    m1,m2,m3,w2=sm
    def term(F,N,f):
        wg=F*(c+2*qv)+N*(d+2*gv+3*Z)+2*f*pv
        def e(j,k,l,C):
            ld=np.log(j);delta=np.log(k/l)/2
            i0=.5*ld**2+m1
            i1=-ld**4/24+w2+(delta**2-ld**2/4)*m1-ld*m2/4-m3/12
            return C*(i0*wg+N*i1)
        return t*(e(h,a,b,2*F-N)+e(a,b,h,N)+e(b,a,h,N))
    return colors(term)
def col_ct(h,a,b,n=64):
    # Symmetrize x and 1-x. The endpoint-only monomials give pure poles.
    t,w=quadrature(n);x=t**3/2;w=3*t**2*w
    x=x[None,:];L=np.log(x);M=np.log1p(-x)
    h=h[:,None];a=a[:,None];b=b[:,None]
    core=col(h,a,b,x,0*x)
    def endpoint(h,a,b,g):
        born,c,d=hard(h,a,b)
        v=(np.log(a)+np.log(b)) if g else 2*np.log(h)
        def term(F,N,f):
            wg=F*(c+2*qv)+N*(d+2*gv+3*Z)+2*f*pv
            ci=N if g else F
            vi=N*v if g else (2*F-N)*np.log(h)+N*np.log(a)
            return born*(ci*wg+N*(vi*L/2))
        return colors(term)
    sx=endpoint(h,a,b,True)+endpoint(a,b,h,False)+endpoint(b,a,h,False)
    delta=2*((L+M)[...,None]*core-(L/x+M/(1-x))[...,None]*sx)
    # For the opposite endpoint log(1-x), the soft kernel must use its own log argument.
    L=M
    sy=endpoint(h,a,b,True)+endpoint(a,b,h,False)+endpoint(b,a,h,False)
    delta+=2*(M/(1-x))[...,None]*(sx-sy)
    return np.einsum('ijk,j->ik',delta,w)
def ct(z,n=64,m=48):
    u,w=quadrature(n)
    # cubically soften both endpoints at detector-energy zero
    g=u*u*(3-2*u);v=(1-u)**2*(1+2*u);D=v+(1-z)*g
    a=(1-z)*g/D;h=z*g*v/D
    W=6*u*(1-u)*w*(g*v)**2/(2*D**3)
    terms=[(a,v,h),(v,a,h),(h,v,a)]
    S=sum(soft_ct(H,A,B,soft_universal()) for H,A,B in [(h,a,v),(v,h,a),(a,h,v)])
    C=sum(col_ct(H,A,B,m) for H,A,B in terms)
    return np.stack([W@S,W@C])
def single(z,n,m,quad=False,exact_ct=False):
    v=finite4(z,n,m,quad)
    if exact_ct:
        from v20virt_gpl import evaluate
        s,c=evaluate(z)
    else:s,c=ct(z)
    res=v.sum(axis=0)-s-c
    print('raw',v.sum(axis=0),'soft',s,'col',c,'result',res,flush=True)
    return dict(angle=z,n=n,m=m,quad=quad,raw=v.tolist(),soft=s.tolist(),collinear=c.tolist(),result=res.tolist())
if __name__=='__main__':
    z=float(sys.argv[1]);n=int(sys.argv[2]);m=int(sys.argv[3]);quad='--quad'in sys.argv
    exact_ct='--gpl'in sys.argv
    obj=single(z,n,m,quad,exact_ct)
    path=root/f'results/v20virt_{z:g}_{n}_{m}{"_quad" if quad else ""}{"_gpl" if exact_ct else ""}.json'
    path.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf-8')


