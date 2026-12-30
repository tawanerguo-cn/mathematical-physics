"""Ordered soft boundary of the triple-collinear splitting. Full CDR tensor test."""
from v9factor import *
def lead(poly):
    if not poly:return 100,O
    # swap y to small w and second transverse v to the soft O(w) shift
    p=poly.compose(u,-u-y*v,a,y*b,y*c,x,1-x-y,H,J,K,e)
    r=min(t[6] for t,w in p.terms())
    return r,T.from_dict({t[:6]+(0,)+t[7:]:w for t,w in p.terms() if t[6]==r})
def verify():
    # common denominator 6 a b c H J K, divide X and/or h as appropriate
    h=1-e;Y=1-x;X=x*Y
    TQ=hard(H,J,K)+hard(J,H,K);TG=hard(K,H,J)
    E=x*c;D=Y*b
    px=x*(1+x*x-e*Y*Y)
    py=Y*(1+Y*Y-e*x*x)
    # h a J times the gluon tensor in hard*P
    Z=-4*h*(H+J+K)*K*(h*H*u*u-2*X*a*J*K)
    Gq=TG*(2*h-4*X)*a*J+Z
    Gg=TG*2*(1-X)**2*h*a*J-X*h*Z/2
    den=6*a*b*c*H*J*K
    want=dict(FFF=(2*TQ*(px*E+py*D),den*X),
              FFA=(TQ*(px*(a-E+D)+py*(a+E-D)),den*X),
              FAA=(Gg*(a+E+D),den*h*a*J*X),
              FFf=(2*Gq*a,den*h*a*J),
              FAf=(Gq*(-a+E+D),den*h*a*J),S=(O,I))
    data=json.loads((root/'results/v9triple.json').read_text())
    info={}
    for name,row in data.items():
        p,d=map(read,row['raw'])
        i,l=lead(p);j,r=lead(d)
        n1,n2=want[name]
        err=l*n2-r*n1
        log(name,i-j,len(l),len(err))
        assert not err and (i-j==-2 or not p)
        info[name]={'power':int(i-j) if p else None,'leading_terms':len(l),'cross_residual':len(err)}
    return info

from v9shape import add, load
from mpmath import mp
from functools import lru_cache
rules={'FFF_Q': ('q',2,0),'FFA_Q':('q',0,1),'FAA_G':('g',2,1),
       'FFf_Q':('f',0,0),'FFf_G':('f',0,2),'FAf_G':('f',2,-1)}
def verify_branches():
    # Spin averaged, a held fixed as w goes to 0. Here x and e are x and epsilon.
    X=x*(1-x)
    p={'q':(2-(3+e)*X,X),'g':(2*(1-X)**2,X),'f':(2*(1-e)-4*X,1-e)}
    ordered=json.loads((root/'results/v9ordered.json').read_text())
    result={}
    for key,(n,d) in load().items():
        k,fc,nc=rules[key]
        def coef(f):
            # Fixed r ray. Can set transverse sqrt(w) changes to zero after checking pole degree.
            assert f
            ff=f.compose(u,v,a,b,c,x,1-x-y,H,J,K,e)
            j=min(t[6] for t,z in ff.terms())
            return j,T.from_dict({t[:6]+(0,)+t[7:]:z for t,z in ff.terms() if t[6]==j})
        i,l=coef(n);j,r=coef(d)
        assert i-j>=-1
        sub={3:x*(1-a),4:(1-x)*(1-a)}
        args=list(T.gens())
        for k0,v0 in sub.items():args[k0]=v0
        pn,pd=p[k]
        assert r.compose(*args)
        assert 6*a*(1-a)*pd*(l.compose(*args) if i==j-1 else O)==fc*pn*r.compose(*args)
        # Ordered variable x=t, e=-epsilon. Test the two branches before integration.
        L=1+x
        F={'q':(2*L**2-(3-e)*x,L**2),'g':(2*(L**2-x)**2,L**4),
           'f':(2*x*((1+e)*L**2-2*x),(1+e)*L**4)}
        f,g=F[k]
        def face(pair):return tuple(read(a).subs({6:0}) for a in pair)
        n0,n1,n2,n3=map(face,ordered[key])
        na,da=add(n1,add(n2,n3));nb,db=n0
        assert 3*na*g==fc*(1+2*e)*f*da
        assert 3*nb*g==nc*(1+2*e)*f*db
        result[key]=dict(fixed_r_power=int(i-j),A=fc,B=nc,split=k)
    return result

def coeff(k,d):
    if k=='q':return (2,d-3,0)
    if k=='g':return (2,-4,2)
    if k=='f':return (0,2,-4/(1+d))
    raise KeyError(k)
@lru_cache(None)
def moment(i,m,d,subtract):
    # integral of t^(2d-1) X^i (1+t)^(-m d)
    n=2*d+i
    z=mp.betainc(n,(m-2)*d+i,0,mp.mpf('.5'))
    return z-(1/(2*d) if subtract and i==0 else 0)
def amplitude(key,d,subtract):
    # d^4 times regulated ordered u projector, mu^2=Q^2=1
    k,ca,cb=rules[key]
    pref=mp.exp(-2*mp.euler*d)/mp.gamma(1+2*d)
    def terms(m):
        return d*sum(v*moment(i,m,d,subtract) for i,v in enumerate(coeff(k,d)) if v)
    return pref*(ca*terms(3)+cb*mp.gamma(1+d)*mp.gamma(1-d)*terms(2)/2)
def analytic(n,r):
    out={}
    circle=[mp.expjpi(mp.mpf(2)*j/n) for j in range(n)]
    for name in rules:
        def project(sub):
            vals=[amplitude(name,r*w,sub) for w in circle]
            return [mp.re(mp.fsum(z*w**(-k) for z,w in zip(vals,circle))/(n*(-r)**k)) for k in range(5)]
        a=project(False);q=project(True)
        out[name]=dict(u=a,corner=[x-y for x,y in zip(a,q)],u_minus_corner=q)
    return out
def check(n=41):
    # Direct projection on bivariate ordered kernel at u=0 without beta integrals.
    import numpy as np
    from v9tc import angular,weights,exp,mul,rational,R
    s,w=weights(n)
    ws=w*np.array([R(2)**(i-1) for i in range(5)])[:,None]
    t=np.r_[R(0),s][:,None];u=t*0;D=1+t
    G,g=angular(t,u,D)
    E=exp(-3*np.log(D))
    pref=np.array([R(str(z)) for z in mp.taylor(lambda b:3*mp.exp(-2*mp.euler*b)/mp.gamma(2+2*b),0,4)])
    out={}
    for key,items in json.loads((root/'results/v9ordered.json').read_text()).items():
        f=[rational(pair,t,u) for pair in items]
        F=mul(E,sum(mul(k,v) for k,v in zip(f,G))+mul(f[0],g)/2)[:,:,0]
        a=mul(pref,mul(F[:,1:],ws).sum(axis=1))*[1,-1,1,-1,1]
        c=mul(pref,F[:,0]/2)*[1,-1,1,-1,1]
        out[key]=dict(u=a,corner=c,u_minus_corner=a-c)
    return out
def solve():
    mp.dps=52
    raw=verify();br=verify_branches()
    U=analytic(28,mp.mpf('.021'));V=analytic(24,mp.mpf('.013'))
    W=check()
    def delta(Y):
        return max(abs(q-mp.mpf(str(z)))/(1+abs(q)) for k,row in U.items()
                   for n,v in row.items() for q,z in zip(v,Y[k][n]))
    d0,d1=delta(V),delta(W)
    assert d0<mp.mpf('1e-25') and d1<mp.mpf('1e-10')
    log(mp.nstr(d0,8),mp.nstr(d1,8))
    def fmt(z):return '0' if abs(z)<mp.mpf('1e-26') else mp.nstr(z,22)
    return dict(notes='Ordered mass-one triple-collinear extension only, no matching. Per quark or gluon parent, Born tree omitted.',
                raw=raw,branches=br,scaled_change=[mp.nstr(d0,9),mp.nstr(d1,9)],powers=list(range(-4,1)),
                kernels={k:{n:list(map(fmt,v)) for n,v in row.items()} for k,row in U.items()})
if __name__=='__main__':
    (root/'results/v10single.json').write_text(json.dumps(solve(),indent=1)+'\n')
