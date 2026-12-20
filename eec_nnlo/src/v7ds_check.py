"""D5 transition checks. All shifted pairs keep both P light-cone fractions."""
import json
from mpmath import mp
from v6ds_check import mdot, boost, dak, ROOT
import v5ad_limits as ref
import v5ad4

P=mp.matrix([1,0,0,1])/2
J=mp.matrix([-1,0,0,1])/2

def inputs():
    return mp.matrix([-3,0,4,5])/30,mp.matrix([0,-4,-3,5])/60

def vf(p,k):
    u=mdot(p,k)
    a,b=mdot(P,p),mdot(J,p)
    A,B=mdot(P,k),mdot(J,k)
    X,Y=a+A,b+B
    m=Y-u/X
    V=2*(u*X*Y-(a*B-b*A)**2)/(u**2*X**2*Y**2)*2*(a*b/(a+b)+A*B/(A+B))
    HF=4*(a*a+A*A)/(u*X**2*(X+m))
    return V,HF

def rotate(p,k,sign=1):
    ax=(p+k)[:3]
    ax=ax/mp.norm(ax)
    q=mp.matrix([*(ax*mp.fdot(ax,p[:3])+sign*ref.cross(ax,p[:3])),p[3]])
    return q,p+k-q

def shift(p,n,d):
    a=mdot(P,p)
    K=p[1:3]+n*d
    b=mp.fdot(K,K)/a
    return b*P+a*J+mp.matrix([0,*K,0])

def candidate(p,k,n,D):
    V,H=vf(p,k)
    t=[(p,shift(k,n,D(mdot(P,k)))),(k,shift(p,n,D(mdot(P,p))))]
    val=(V-H)/4
    corr=0
    for q,r in t:
        v,h=vf(q,r)
        c=vf(*rotate(q,r))[0]
        val-=(v-h)/8
        corr+=(v-c)/16
    return val,val+corr

def event(lam,b,c,n,p,k):
    g=c*P+b*J+lam*mp.matrix([0,*(mp.sqrt(b*c)/lam*n),0])
    return boost([P,J,p*lam,k*lam,g])

def residue(p,k,d,spin):
    """Azimuthal integral of one translated U. Include the reflected event.
    The generic distinct-root formula is for d>0 away from threshold radii.
    """
    a,b=mdot(P,p),mdot(J,p)
    A=mdot(P,k)
    X=a+A
    e=p[3]
    def pieces(z):
        h=k[1]+d*(z+1/z)/2
        j=k[2]+d*(z-1/z)/(2*mp.j)
        B=(h*h+j*j)/A
        Y=b+B
        E=(A+B)/2
        t=e+E
        u=a*B+A*b-2*(p[1]*h+p[2]*j)
        Z=X+Y-u/X
        L=t*t-u
        W=(u*X*Y-4*(t*a-e*X)**2)*(E*(2*X-a*a/e)-A*A)
        if spin:
            g=(p[1]*j-p[2]*h)**2
            r=e*L-(Y-X)/2*(e*t-u/2)
            D=t*r-e*X*L
            v=u*X*Y*L**2-4*D**2-4*t*t*g*L
            f=E*(2*X*L**2-r*r/e)-(X*L-r)**2-(1+E/e)*g*L
            M=v*f-8*t*D*(2*(X*L-r)-2*E*r/e)*g*L
            num=Z*(L**4*W+M)-4*(a*a+A*A)*u*Y**2*E*L**4
        else:
            num=Z*2*W-4*(a*a+A*A)*u*Y**2*E
        return (u,Y,E,Z,L,num)
    # The Laurent factors have widths 1,1,1,1,2. Reconstruct each via DFT.
    zeta=mp.exp(2*mp.pi*mp.j/5)
    vals=[pieces(zeta**k) for k in range(5)]
    C=X**2
    poles=[]
    width=0
    for i,(r,n) in enumerate(((1,2),(1,2),(1,1),(1,1),(2,4 if spin else 0))):
        if n==0:continue
        coef=[sum(vals[l][i]*zeta**(-l*j) for l in range(5))/5 for j in range(r,-r-1,-1)]
        assert abs(coef[0])>mp.mpf('1e-22')
        C*=coef[0]**n
        width+=r*n
        for root in mp.polyroots(coef,maxsteps=200,extraprec=80):
            assert abs(abs(root)-1)>mp.mpf('1e-16')
            poles.append((root,n))
    result=0
    for i,(z,n) in enumerate(poles):
        if abs(z)>1:continue
        def regular(w):
            den=C*mp.fprod((w-r)**m for j,(r,m) in enumerate(poles) if i!=j)
            return w**(width-1)*pieces(w)[-1]/den
        result+=mp.diff(regular,z,n-1)/mp.factorial(n-1)
    assert abs(result.imag)<mp.mpf('1e-32')
    return result.real

def azimuth(n,p,k,d):
    out=[0,0]
    for j in range(n):
        t=mp.pi*(2*j+1)/n
        r=shift(k,mp.matrix([mp.cos(t),mp.sin(t)]),d)
        v,h=vf(p,r)
        vp=sum(vf(*rotate(p,r,s))[0] for s in (-1,1))/2
        out[0]+=v-h
        out[1]+=(v+vp)/2-h
    return [x/n for x in out]

def angles():
    # Generic non-symmetric pair; avoid repeated roots by a rational spatial rotation.
    p,k=inputs()
    p=mp.matrix([-1,2,2,3])/17
    d0=mp.norm(p[1:3]*mdot(P,k)/mdot(P,p)-k[1:3])
    rows=[]
    for t in ['.50','.85','1.15','1.65']:
        d=d0*mp.mpf(t)
        a=[residue(p,k,d,j) for j in (False,True)]
        b=azimuth(640,p,k,d)
        rows.append([float(t),*map(float,a),*map(float,b),float(max(abs(c-e) for c,e in zip(a,b)))])
    return dict(d0=float(d0),columns=['d/d0','U','U_mirror_spin','direct_U','direct_mirror_spin','max_abs_error'],rows=rows)

def layer(program):
    p,k=inputs()
    n=mp.matrix([1,0])
    rows=[]
    stages=[10,15,20]
    for a in map(mp.mpf,['.25','.5','.66']):
        for v in map(mp.mpf,['.02','.10','1']):
            if a<.5:D=lambda A:v/A
            if a==.5:D=lambda A:v/(1+A)
            if a>.5:D=lambda A:v
            val,rot=candidate(p,k,n,D)
            pts=[]
            ws=[]
            for L in stages:
                lam=mp.mpf(10)**(-L)
                c=lam**a
                if a<.5:b=(v**2*lam**4*c)**(mp.mpf(1)/3)
                if a==.5:c=v*lam**a;b=c*lam
                if a>.5:b=v**2*lam**2/c
                pts.append(event(lam,b,c,n,p,k))
                ws.append((b*c*lam**3,lambda A,B=b,C=c,l=lam:mp.sqrt(B*C)/l*B/(B+l*C*A)))
            for h,(mode,target) in enumerate([(0,val),(2,rot)]):
                ys=ref.evaluate(program,pts,mode)
                for L,(r,s,d),(w,D0) in zip(stages,ys,ws):
                    z=w*(r-s-d)
                    at=candidate(p,k,n,D0)[h]
                    rows.append([float(a),float(v),mode,L,float(target),float(at),float(z),float(abs(z-at))])
    return dict(columns=['alpha','v','mode','L','limit','profile_at_finite_d','full','abs_error_vs_profile'],rows=rows)

def near_collinear(program):
    p,k=inputs()
    A=mdot(P,k)
    h=p[1:3]*A/mdot(P,p)-k[1:3]
    n=h/mp.norm(h)
    pts=[]
    cfg=[]
    lam=mp.mpf('1e-20')
    for j in range(1,6):
        for sign in (-1,1):
            eps=sign*mp.mpf(10)**(-j)
            v=(1+A)*mp.norm(h)*(1+eps)
            c=v*mp.sqrt(lam)
            b=c*lam
            pts.append(event(lam,b,c,n,p,k))
            cfg.append((eps,b*c*lam**3,candidate(p,k,n,lambda a:v/(1+a))))
    raw=ref.evaluate(program,pts,0)
    rot=ref.evaluate(program,pts,2)
    rows=[]
    for (eps,w,(raw0,rot0)),(h,s,d),(H,S,D) in zip(cfg,raw,rot):
        K=w*(h-s-d)
        R=w*(H-S-D)
        rows.append(list(map(float,(eps,eps**2*K,eps*R,eps**2*raw0,eps*rot0))))
    return dict(lambda_exponent=-20,columns=['eps','eps2_full_off','eps_full_rot','eps2_profile_off','eps_profile_rot'],rows=rows)

def spin_windows(program):
    p,k=inputs()
    n=mp.matrix([1,0])
    pts=[]
    cfg=[]
    for L in (10,15,20):
        lam=mp.mpf(10)**-L
        for a,beta in (('.25','1.60'),('.25','1.85'),('.60','1.85'),('.85','1.88')):
            c=lam**mp.mpf(a)
            b=lam**mp.mpf(beta)
            pts.append(event(lam,b,c,n,p,k))
            cfg.append((L,float(a),float(beta),b*c*lam**3))
    obs=[ref.evaluate(program,pts,m) for m in (0,1,2)]
    rows=[[L,a,beta,*[float(w*(h-s-d)) for h,s,d in sample]] for (L,a,beta,w),sample in zip(cfg,zip(*obs))]
    return dict(shift=float(candidate(p,k,n,lambda a:0)[1]),columns=['L','alpha','beta','off','linear','sqrt'],rows=rows)

def shell():
    # Leading terms only, with the same u >= .03 projection as v5 and v6.
    prior=json.loads((ROOT/'results/v6ds_check.json').read_text())['shell']
    rows=[[i,ordered,5*ordered/3,mean,se] for i,ordered,mean,se in prior['rows']]
    return dict(v_min=prior['v_min'],coefficient=prior['ordered_coefficient']*5/3,
                columns=['j','ordered','ordered_plus_extra','v5_average','v5_se'],rows=rows)

def matching():
    """Independent real integrals: angular potential and a Gaussian soft probe."""
    with mp.workdps(45):
        def kernel(x):
            # Use x=1-t^2 to soften the endpoint log.
            z=(1-x*x)
            if z==1:return 0
            v=2*mp.ellipk(z*z)/mp.pi
            return 2*x*((1-v)/z-v)
        def gauss(t):
            return (mp.erfc(t)-mp.exp(-t*t/2)*mp.besseli(0,t*t/2))/t
        a=mp.quad(kernel,[0,1])
        b=mp.quad(gauss,[0,1,5,mp.inf])
        u=-2*mp.log(2)
        return dict(angular=mp.nstr(a,35),gaussian=mp.nstr(b,35),analytic=mp.nstr(u,35),
                    max_error=float(max(abs(a-u),abs(b-u))))

def stable_probe():
    """Same physical kernel. Avoid subtracting a=Dak.x from one in pmap5to4."""
    src=(v5ad4.WORK/'probe2.f').read_text()
    zcode='      z=(1d0-rho+yau*(1d0-rho-2d0*y)/(yub+yab))/2d0'
    assert src.count(zcode)==1
    src=src.replace(zcode,"""
      dr=4d0*y*(1d0-y)*yau*yub/yaub/yab/(1d0+rho)
      z=(-dr+yau*(-dr-2d0*y)/(yub+yab))/2d0""")
    begin=src.index('      subroutine pmap5to4(')
    end=src.index('      end\n',begin)
    block=src[begin:end]
    call='      call DAK(y(i1,i2),y(i2,i3),y(i1,i3),a,b,c)'
    assert block.count(call)==1
    block=block.replace('real(8)             :: a,b,c','real(8)             :: a,b,c,xa,u1,v1,w1,r1')
    assert block.count('(1d0-a)')==3
    block=block.replace('(1d0-a)','xa').replace(call,call+"""
      u1=y(i1,i2)
      v1=y(i2,i3)
      w1=y(i1,i3)
      r1=4d0*b*(1d0-b)*u1*v1/((u1+v1+w1)*w1)
      r1=r1/(1d0+sqrt(1d0+r1))
      xa=-(r1+v1*(2d0*(1d0-b)+r1)/(u1+w1))/2d0""")
    src=src[:begin]+block+src[end:]
    begin=src.index('      subroutine pmap5to4to3C(')
    end=src.index('      end\n',begin)
    block=src[begin:end]
    call='      call DAK(y12,y23,y13,a1,b1,c1)'
    assert block.count(call)==1
    block=block.replace('(1d0-a1)','xa1').replace(call,call+"""
      dr=4d0*b1*(1d0-b1)*y12*y23/((y12+y23+y13)*y13)
      dr=dr/(1d0+sqrt(1d0+dr))
      xa1=-(dr+y23*(2d0*(1d0-b1)+dr)/(y12+y13))/2d0""")
    return v5ad4.compile_code(src[:begin]+block+src[end:],'probe7')

def fraction_probe(program):
    rows=[]
    for L in [8,12,16]:
        lam=mp.mpf(10)**-L
        eps=lam**mp.mpf('.25')
        c=mp.sqrt(lam)
        p,k=inputs()
        q=P+eps*J+mp.matrix([0,mp.sqrt(eps),0,0])
        h=mp.findroot(lambda x:x**3-x**2-1,1.5)
        for typ in [0,1]:
            if typ==0: 
                a,g=p,q
                b=lam*c*eps*h*h
                n=mp.matrix([-1,0])
            else:
                a,g=q,p
                b=lam*c*mdot(P,p)**2/eps
                n=mp.matrix([1,0])
            def err(w,theta):
                m=n[0]*mp.matrix([mp.cos(theta),mp.sin(theta)])
                G=c*P+b*w*J+mp.matrix([0,*(mp.sqrt(b*w*c)*m),0])
                _,K=dak(P,G,lam*g)
                v=K[1:3]/mdot(P,K)-a[1:3]/mdot(P,a)-eps*mp.matrix([3,4])/5
                return tuple(v)
            w,theta=mp.findroot(err,(1,0),tol=mp.mpf('1e-64'))
            n=n[0]*mp.matrix([mp.cos(theta),mp.sin(theta)])
            b=b*w
            G=c*P+b*J+mp.matrix([0,*(mp.sqrt(b*c)*n),0])
            _,K=dak(P,G,lam*g)
            j=mdot(a,K)/lam
            T=event(lam,b,c,n,a,g)
            raw=[]
            for mode in [0,2]:
                H,S,D=ref.evaluate(program,[T],mode)[0]
                raw.append(b*c*lam**3*(H-S-D))
            rows.append([L,typ,*map(float,[eps,j,raw[0],raw[1],j*raw[0],mp.sqrt(j)*raw[1]])])
    return dict(columns=['L','small_is_spectator','eps','j','off','sqrt','j_off','sqrtj_rot'],rows=rows)

def ordered_probe(program):
    pts=[];cfg=[]
    for T in [1,4]:
        tau=mp.mpf(10)**(-T)
        for L in [14]:
            lam=mp.mpf(10)**-L
            c=mp.mpf('0.0001')
            b=c*tau
            n=mp.matrix([1,0])
            g=c*P
            i=P+tau*J+mp.matrix([0,*(mp.sqrt(tau)*n),0])
            p=inputs()[0]
            for k in (2,4,6,8,9):
                eps=mp.mpf(10)**-k
                for sign in (-1,1):
                    q=P+eps*J+mp.matrix([0,0,sign*mp.sqrt(eps),0])
                    pts.append(boost([i,J,p*lam,q*lam,g]))
                    cfg.append((T,L,k,b*c*lam**3))
    ys=ref.evaluate(program,pts,2)
    rows=[]
    for i in range(0,len(pts),2):
        T,L,k,w=cfg[i]
        obs=[float(w*(r-s-d)) for r,s,d in ys[i:i+2]]
        rows.append([T,L,k,*obs,sum(obs)/2])
    return dict(columns=['T','L','k','minus','plus','mean'],rows=rows)

def run():
    old=v5ad4.WORK
    try:
        v5ad4.WORK=ROOT/'build/v7ds'
        with mp.workdps(90):
            program=ref.build(True)
            stable=stable_probe()
            return dict(ordered=ordered_probe(stable),fraction=fraction_probe(stable),layer=layer(program),near_original=near_collinear(program),near=near_collinear(stable),windows=spin_windows(program),
                        azimuth=angles(),shell=shell(),matching=matching())
    finally:
        v5ad4.WORK=old

if __name__=='__main__':
    out=run()
    (ROOT/'results/v7ds_check.json').write_text(json.dumps(out,indent=2)+'\n')
    for key,val in out.items():print(key,val['rows'][-1] if 'rows' in val else val)
