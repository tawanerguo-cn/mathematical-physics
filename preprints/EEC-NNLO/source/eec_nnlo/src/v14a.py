"""A5 moment: combine (h), (r), (v) and (ad) at identical five-body kinematics.
The separate wide-angle soft term is checked but not integrated here.
"""
from v12a import SD,T,axis,kernel,soft,ROOT,json,mp,sp

def A(a,v,d):
    return 2*a/(v*d)+(v*v+d*d)/(v*d*(a+v+d))

def added(S,x,eta,y,phi):
    """Return h times (r) and (ad) kinematic functions, without signs or halves."""
    L=1-S;h=S*eta;g=(S-h)*x;v=(S-h)*(1-x)
    a=L*(1-eta)*(1-y)
    d=L*((1-x)*y+x*eta*(1-y)+2*mp.sqrt(x*(1-x)*eta*y*(1-y))*mp.cos(phi))
    k=L-a-d
    C=k+d+h;U=axis(d,h,k,a,v,g)
    D=a+v+d;V=axis(v,d,a,g,h,k)
    return h*SD(d,h,k)*T(U,1-C-U,C),h*A(a,v,d)*T(D,V,1-D-V)

def star(S,q,y,phi):
    L=1-S;a=q/(1+q)
    M=y+q*(1-y)+2*mp.sqrt(q*y*(1-y))*mp.cos(phi)
    f=lambda y:T(L*(1-y),S,L*y)
    return L*(((y+q*(1-y))*f(y)-2*a*f(a))/M-f(y))

def high(S,r,w,y,phi):
    x=1-r*w;e=x*r;L=1-S
    F,B,C,H,P=kernel(S,x,e,y,phi)
    D,V=added(S,x,e,y,phi)
    scale=(1-e)*r*w*L
    old=scale*(F-B-C-H-P)
    val=old+scale*(C+V-D)/2
    return old,scale*C/2,scale*V/2,-scale*D/2,val,val-star(S,1/w,y,phi)

def symbolic():
    r,w,y,S,m,z,b,c,a=sp.symbols('r w y S m z b c a')
    L=1-S;x=1-r*w;eta=x*r
    v=S*(1-eta)*r*w;g=S*(1-eta)*x;h=S*eta
    d=L*r*m;aa=L*(1-eta)*(1-y);k=L-aa-d
    fun=[SD(v,h,g),A(aa,v,d),SD(d,h,k)]
    coeff=[sp.cancel(v*h*e/S) for e in fun]
    col=[sp.factor(f.subs(w,0).subs(m,1-y)) for f in coeff]
    so=[sp.factor(f.subs(r,0)) for f in coeff]
    for e,t in zip(col,[1+(1-r)**2,1+(1-r)**2,0]):
        assert sp.cancel(e-t)==0
    for e,t in zip(so,[2,2*(1-y)/m,2*w*y/m]):
        assert sp.cancel(e-t)==0
    pol=[sp.factor(sp.cancel(b*f).subs(b,0)) for f in [SD(b,(1-z)*c,z*c),A(z*a,(1-z)*a,b)]]
    for p in pol:assert sp.cancel(p-(1+z*z)/(1-z))==0
    # h=0, x fixed, regular d. Equal gg iteration residues.
    gg=[sp.factor(sp.cancel(b*SD(b1,b,b2)).subs(b,0)) for b1,b2 in [(1-x,x),(y*(1-x),y*x)]]
    assert gg[0]==gg[1]
    return {k:list(map(str,v)) for k,v in dict(hard=col,soft=so,true_r_l=pol,gg=gg).items()}

def direct():
    import numpy as np,inspect
    import v10a_shift as source
    env=vars(source).copy()
    code=inspect.getsource(source.make).replace('make(h','make(x,X,t,h').replace(';x=.43','').replace('t=.28;X=.56','')
    exec(code,env)
    rng=np.random.default_rng(14074)
    err=[];n=0
    def ant(a,j,b):
        s=source.s
        return 2*s(a,b)/(s(a,j)*s(j,b))
    for k0 in range(192):
        X,t=rng.uniform(.2,.93),rng.uniform(.12,.88)
        x=rng.uniform(.12,.99);eta=rng.uniform(.01,.83);S=.2704
        if k0%2==0:
            r=rng.uniform(.03,.12);w=rng.uniform(.01,.96)
            x=1-r*w;eta=x*r
        n+=int(eta>2*x*(1-eta)*X*t*(1-t))
        p=env['make'](x,X,t,S*eta,rng.uniform(-3,3))[0]
        p[1,:3]=rng.normal(size=3)
        p[1,:3]*=p[1,3]/np.linalg.norm(p[1,:3])
        i,R,j,k,l=p;I,K=source.combine(i,j,k)
        phi=np.arctan2(K[1],K[0])-np.arctan2(R[1],R[0])
        y=(1+R[2]/R[3])/2
        F,B,C,_,_=map(float,kernel(S,x,eta,y,phi))
        D,V=map(float,added(S,x,eta,y,phi))
        M,N=source.combine(I,l,K)
        softj=ant(M,j,N)-ant(I,j,K)-ant(M,j,R)-ant(N,j,R)+ant(I,j,R)+ant(K,j,R)
        U=source.SD(i,j,k)
        pred=np.array([-F*U,B*U,C*U,D*U/2,-C*(U+softj)/2,-V*U/2])/(16*S*eta)
        raw=source.inspect(5,10,p=source.centre(p))[2][0,0]
        ref=np.array([raw[1],raw[15]+raw[67],raw[16]+raw[68],raw[31]+raw[76],raw[35]+raw[79],raw[42]+raw[88]])
        err.append(abs(pred-ref)/(1+abs(ref)+abs(pred)))
    e=np.max(err,axis=0)
    print(e)
    assert max(e)<2e-9,e
    return dict(n=len(err),exterior=n,callbacks=[[1],[15,67],[16,68],[31,76],[35,79],[42,88]],maximum=e.astype(float).tolist())

def rays():
    out={}
    with mp.workdps(95):
        for name in ('high','exterior','soft_low','soft_high','joint','cap','gg'):
            rows=[]
            for n in (3,6,9,12,15):
                t=mp.mpf(10)**(-n)
                S,r,w,y,phi=map(mp.mpf,['.31','.17','.53','.37','.54'])
                if name in ('high','exterior','joint'):w=t
                if name=='exterior':r=mp.mpf('.67')
                if name in ('soft_low','soft_high','joint'):r=t
                if name=='soft_low':w=mp.mpf(3)
                if name=='gg':w=1/t;r=mp.mpf('.54')*t
                if name=='cap':
                    x=1-r*w;y=x*x/(w+x*x);phi=mp.pi+t
                row=high(S,r,w,y,phi)
                rows.append([n]+list(map(float,row)))
            out[name]=rows
    return out

def by_triangles(n):
    """Direct integration over (S,a,y) after the phi integral. No polylogs."""
    import numpy as np
    z,p=np.polynomial.legendre.leggauss(n)
    u=(1+z)/2
    # cubic smoothing at both ends
    den=u**3+(1-u)**3
    p=p*1.5*(u*(1-u)/den)**2
    z=u**3/den
    a=z[:,None];t=z[None,:];pq=p[:,None]*p[None,:]
    total=0.
    for S,wt in zip(z,p):
        L=1-S
        def E(y):
            b=L*(1-y);c=L*y
            return 2*b*(S*S+c*c+2*b)/((b+S)*(c+S))
        term=(t*(E(a*t)+E(1-(1-a)*t))-2*E(a))/(1-t)
        total+=2*wt*np.sum(pq*term)
    return float(total)

def projected(S):
    L=1-S
    c=2*S-8+8/(1+S)+4/L
    return 2*(8-2*L-c*(2*mp.polylog(2,L)+mp.log(S)**2/2))

def angular_moment(n):
    """Integrate the measured pairs over z,t directly, before resolving either direction."""
    import numpy as np
    from scipy.special import roots_legendre
    u,p=roots_legendre(n);u=(1+u)/2
    den=u**3+(1-u)**3
    p=p*1.5*(u*(1-u)/den)**2
    y=u**3/den;v=(1-u)**3/den
    z=y[:,None];Z=v[:,None];t=y[None,:];T=v[None,:]
    den=T+t*Z;d=z*t*T/den;e=t*Z/den;f=T
    def W(a,b,c):return (b*b+c*c+2*a)/(b*c)*np.log(a*c/(a+c)**2)
    val=(t*T)**2/den**3*(W(d,e,f)+W(e,f,d)+W(f,d,e))
    return float(np.sum(2*z*Z*val*p[:,None]*p[None,:]))

def integrals():
    with mp.workdps(43):
        value=mp.mpf(5)/2+28*mp.zeta(2)-48*mp.zeta(2)*mp.log(2)-4*mp.zeta(3)
        num=mp.quad(projected,[0,.05,.25,.5,.9,1])
        assert abs(num-value)<mp.mpf('1e-35')
        checks=[]
        for S,a in [(mp.mpf('.1'),mp.mpf('.79')),(mp.mpf('.51'),mp.mpf('.3')),(mp.mpf('.93'),mp.mpf('.04'))]:
            L=1-S;q=a/(1-a)
            E=lambda y:L*T(L*(1-y),S,L*y)
            test=2*mp.quad(lambda y:E(y)*mp.log(y*(1-y)),[0,.05,.5,1])
            err=abs(test-projected(S))
            others=[]
            for y in (a/2,(1+a)/2):
                obs=mp.quad(lambda phi:star(S,q,y,phi),[0,mp.pi])/mp.pi
                est=((y+a-2*a*y)*E(y)-2*a*(1-a)*E(a))/abs(y-a)-E(y)
                others.append(abs(obs-est))
            assert max(err,*others)<mp.mpf('1e-36')
            checks.append(dict(S=str(S),a=str(a),phi_errors=list(map(str,others)),y_error=str(err)))
        rows=[[n,by_triangles(n)] for n in [24,48,96,160]]
        assert abs(rows[-1][1]-float(value))<2e-8,rows
        moments=[[n,angular_moment(n)] for n in (32,64,128,256)]
        assert abs(moments[-1][1]-float(value))<2.e-10
        return dict(open_angle_moment=moments,merged_soft=str(value),projected_numeric=str(num),triangles=rows,checks=checks)


def dalitz(z):
    """Fix each of the three measured pairs on the three-body Dalitz simplex."""
    def integrand(t):
        den=1-z*t;d=z*t*(1-t)/den;e=t*(1-z)/den;f=1-t
        def W(a,b,c):return (b*b+c*c+2*a)/(b*c)*mp.log(a*c/(a+c)**2)
        return (t*(1-t))**2/den**3*(W(d,e,f)+W(e,f,d)+W(f,d,e))
    return mp.quad(integrand,[0,.5,.9,.99,1])

def spectator(z):
    """Independently fix the angle in the rest frame of I+K, including both roots."""
    S0=z/(1+mp.sqrt(1-z))**2
    def pair(S,r,t):
        def W(y):
            b=(1-S)*y
            return (S*S+b*b+2*(1-S)*(1-y))/(S*b)
        return (W(r)+W(t))*mp.log(r*t)
    def cross(S):
        L=1-S;den=1-L*z;r=S*z/den;t=(1-z)/den
        return pair(S,r,t)*L**2*S**2/den**3
    def inner(x):
        S=S0*(1-x*x);L=1-S
        # sqrt(discriminant)=x sqrt(1-S S0)
        k=mp.sqrt(1-S*S0)
        r=2*S*(1-z)/(z*L*(L+x*k))
        return 2*S0*pair(S,r,1-r)*S**2/(z**3*k)
    return mp.quad(cross,[0,.1,.5,1])+mp.quad(inner,[0,.25,.7,1])

def angles():
    rows=[]
    with mp.workdps(34):
        for s in ('.01','.05','.1','.25','.5','.75','.9','.95','.99'):
            z=mp.mpf(s);a=dalitz(z);b=spectator(z)
            err=abs(a-b)/(1+abs(a))
            assert err<mp.mpf('1e-27'),(s,a,b)
            rows.append(dict(z=s,dalitz=str(a),spectator=str(b),scaled_difference=str(err)))
    return rows

if __name__=='__main__':
    out=dict(angles=angles(),symbolic=symbolic(),direct=direct(),integrals=integrals(),rays=rays(),
             columns=['n','old_B','v_without_wide_angle','ad','r','merged_B','merged_B_minus_merged_soft'],
             scope='A5 one ordered group before -1/16 and upstream splitting. Wide-angle term tested separately, excluded in projections. Physical r-l pole retained separately. No full moment.')
    print(out['integrals'])
    (ROOT/'results/v14a.json').write_text(json.dumps(out,indent=1)+'\n')
