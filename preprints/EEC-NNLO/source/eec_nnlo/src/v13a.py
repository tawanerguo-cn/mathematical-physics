"""A40 high-q sector: two intersecting faces, spectator pole retained separately."""
from v12a import SD,T,soft,kernel,ROOT,json,mp,sp
from v12soft import sphere,primitive,pieces

def scaled(S,r,w,y,phi):
    x=1-r*w;eta=x*r;L=1-S
    f,b,c,d,p=kernel(S,x,eta,y,phi)
    J=x*r*w*L*(f-b-c-d-p)
    Jstar=soft(S,1/w,y,phi)
    C=L*T(L*(1-y),S,L*y)
    B=(1-eta)*J/x
    G=B-Jstar-(2*r-r*r)*C
    return J,Jstar,J-Jstar,B,G

def symbolic():
    r,w,n,X,t=sp.symbols('r w n X t')
    x=1-r*w;e=x*r;g=(1-e)*x;v=(1-e)*r*w
    jac=sp.Matrix([x,e]).jacobian((r,w)).det()
    assert sp.expand(jac-x*r)==0
    b=sp.cancel((1-e)*r*w*e*SD(v,e,g))
    assert sp.cancel(b.subs(w,0)-1-(1-r)**2)==0
    assert sp.cancel(b.subs(r,0)-2)==0
    c=sp.cancel((1-e)*r*w*e*SD(g,e,v)/(w*r**2))
    assert c.as_numer_denom()[1].subs({w:0,r:0})!=0
    # n-th moment in X,t, divided by 2**n * Beta(n,n)
    P=sp.cancel(X**2*t*(1-t)*SD(X*t,X*(1-t),1-X))
    R=sum(a*sp.rf(n,j)/sp.rf(2*n,j)/(n+i) for (i,j),a in sp.Poly(P,X,t).terms())
    R=sp.apart((n+3)*R/2,n)
    assert sp.cancel(R-sp.Rational(13,32)+19/(96*(2*n+1))-7/(12*(n+2))+2/(n+1)-3/n)==0
    return dict(jacobian=str(sp.factor(jac)),w0_weighted_second=str(sp.factor(b.subs(w,0))),moment=str(R))

def rays():
    out={}
    with mp.workdps(110):
        for name in ['collinear','soft','joint','soft_cap','collinear_cap','both_caps','Ssmall','Lsmall','ysmall']:
            rows=[]
            for n in [3,6,9,12,15]:
                z=mp.mpf(10)**(-n)
                S,r,w,y,phi=map(mp.mpf,['.31','.2','.53','.37','.54'])
                if name!='collinear' and name!='collinear_cap':r=z
                if name!='soft' and name!='soft_cap':w=z
                if name=='Ssmall':S=z
                if name=='Lsmall':S=1-z
                if name=='ysmall':y=z
                x=1-r*w
                if 'cap' in name:y=x*x/(x*x+w);phi=mp.pi+z
                m=(w*y+x*x*(1-y)+2*x*mp.sqrt(w*y*(1-y))*mp.cos(phi))/(w+x*x)
                line=scaled(S,r,w,y,phi)
                rows.append([n]+list(map(float,[m,*line,mp.sqrt(m)*line[-1]])))
            out[name]=rows
    return out

def direct():
    import numpy as np,inspect
    import v10a_shift as source
    env=vars(source).copy()
    code=inspect.getsource(source.make).replace('make(h','make(x,X,t,h').replace(';x=.43','').replace('t=.28;X=.56','')
    exec(code,env)
    rng=np.random.default_rng(13031)
    err=[]
    for _ in range(128):
        X,t=rng.uniform(.3,.92),rng.uniform(.16,.84)
        a=2*X*t*(1-t)
        r,w=rng.uniform(.12,.99)*a/(1+a),rng.uniform(.01,.99)
        x=1-r*w;eta=r*x;S=.2704
        p=env['make'](x,X,t,S*eta,rng.uniform(-3,3))[0]
        p[1,:3]=rng.normal(size=3)
        p[1,:3]*=p[1,3]/np.linalg.norm(p[1,:3])
        i,R,j,k,l=p;I,K=source.combine(i,j,k)
        phi=np.arctan2(K[1],K[0])-np.arctan2(R[1],R[0])
        y=(1+R[2]/R[3])/2
        F,B,C,_,_=map(float,kernel(S,x,eta,y,phi))
        pred=np.array([-F,B,C])*source.SD(i,j,k)/(16*S*eta)
        raw=source.inspect(5,10,p=source.centre(p))[2][0,0]
        ref=np.array([raw[1],raw[15]+raw[67],raw[16]+raw[68]])
        err.append(abs(pred-ref)/(1+abs(ref)+abs(pred)))
    e=np.max(err,axis=0)
    assert max(e)<2e-10,e
    return dict(n=len(err),callbacks=[[1],[15,67],[16,68]],maximum=e.astype(float).tolist())

def full(S):
    l,a,b=pieces(S)
    return 16-2*l-4*a[0]*mp.polylog(2,l)+4*b[0]*mp.polylog(2,-l/S)

def boundary(n=48):
    """Finite upper-bound shift computed after removing only the w=0 log."""
    import numpy as np
    z,p=np.polynomial.legendre.leggauss(n)
    z=(1+z)/2;p=p/2
    X=z[None,:];t=z[:,None]
    weight=X*SD(X*t,X*(1-t),1-X)
    a=2*X*t*(1-t);a=a/(1+a)
    def difference(w):
        d=4*w*a*a/(1+np.sqrt(1-4*w*a*a))**2
        return a*d
    delta=difference(1)
    exact=-2*delta+delta**2/4+(4*a-a*a)*np.log1p(delta/a)
    num=sum(q*difference(w)*(2-a-difference(w)/2)/w for q,w in zip(p,z))
    scale=8*np.pi**2/6-11
    return [float(scale*(p@(weight*k)@p)) for k in (exact,num)]

def integrals():
    import numpy as np
    with mp.workdps(41):
        z=mp.zeta(2);u=mp.zeta(3);d=mp.log(2)
        V=4+28*z-48*z*d-12*u
        Vhi=mp.mpf(23)/4+13*z-31*d-28*z*d+22*u
        numeric=mp.quad(lambda t:full(t)-primitive(t,mp.mpf(1)),[0,.1,.5,.9,1])
        assert abs(numeric-Vhi)<mp.mpf('1e-32')
        rows=[]
        for s in ['.02','.31','.85']:
            S=mp.mpf(s);L,a,b=pieces(S)
            c=L-4+a[0]*a[1]+b[0]*b[1]
            high=mp.quad(lambda w:(sphere(S,1/w)+2*c)/w,[0,.1,1])
            err=high-full(S)+primitive(S,mp.mpf(1))
            assert abs(err)<mp.mpf('1e-32')
            rows.append(dict(S=s,high=str(high),residual=str(err)))
        h=mp.atanh(1/mp.sqrt(3))
        I=mp.mpf(25)/4-127*h/(4*mp.sqrt(3))+47*h*h/2
        def term(n):
            return (-1)**(n-1)*2**n*mp.beta(n,n)*(mp.mpf(13)/32-19/(96*(2*n+1))-2/(n+1)+7/(12*(n+2))+3/n)
        series=mp.fsum(term(mp.mpf(i)) for i in range(1,141))
        assert abs(I-series)<mp.mpf('1e-38')
        t,p=np.polynomial.legendre.leggauss(56)
        X=(1+t[None,:])/2;t=(1+t[:,None])/2;p=p/2
        a=2*X*t*(1-t);a=a/(1+a)
        quad=float(p@(X*SD(X*t,X*(1-t),1-X)*(2*a-a*a/2))@p)
        assert abs(quad-float(I))<3e-14
        tail=[boundary(n) for n in (24,48,80)]
        assert np.ptp(tail)<2.e-14
        return dict(upper_shift_24_48_80=tail,high_q_soft=str(Vhi),high_q_numerical=str(numeric),soft_total=str(V),fixed_S=rows,
                    collinear_Xt=str(I),series140=str(series),direct_Xt=quad,
                    collinear_log_coefficient_before_minus_1_over_16=str((8*z-11)*I))
if __name__=='__main__':
    out=dict(symbolic=symbolic(),direct=direct(),columns=['n','m','J','Jstar','J-Jstar','B','G','sqrt(m)*G'],
             rays=rays(),integrals=integrals(),scope='A40 plus same-side iterations in U only. Subtractions retained, no total moment.')
    print(out['integrals'],out['direct'])
    (ROOT/'results/v13a.json').write_text(json.dumps(out,indent=1)+'\n')
