"""Cross-check the v20rad certificates and transformations without numerical fitting."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from flint import ctx,fmpz_mpoly_ctx
ctx.threads=1
from v20input import results,getlines
import json
import v20rad_rr as rr
import v20rad_sharp as sharp
import v20rad_rvproof as rv
import v20rad_uv as uv
import v20rad_support as support

def read(name):
    return json.loads((results/('v20rad_'+name+'.json')).read_text(encoding='utf8'))
def norm(value):return json.loads(json.dumps(value))

def certificates():
    old=rr.verify();old.update(rr.inputs());assert norm(old)==read('RR')
    new=sharp.verify();new.update(sharp.audit());assert norm(new)==read('RR_sharp')
    q=rv.inequalities();q.update(rv.audit());assert norm(q)==read('RV')
    assert norm(dict(UV=support.uv(),VV=support.vv()))==read('support')
    for (e,m,v),(E,Y)in zip(getlines('MRR'),getlines('RR'),strict=True):
        assert e==E
    projected=read('UV')['rows']
    for i,((e,m,v),data)in enumerate(zip(getlines('MUV'),projected,strict=True)):
        assert norm(uv.confirm(i,e,uv.spec[i]))==data
    print('Recomputed RR, RV and UV certificates, checked VV archive indices and denominators.')

def angular():
    # x0bar=x, x1bar=y, xjbar=j^2, d=a*j*t, s=a*r. A,B,C are arbitrary dot products.
    R=fmpz_mpoly_ctx.get(('a','y','j','t','r','w','A','B','C'))
    a,y,j,t,r,w,A,B,C=R.gens()
    x=1-y-j**2
    rel=(x+y)*a**2-x*y
    d=a*j*t;s=a*r;D=1+d*d
    # Direct D times Q_L from six edges, with w=W. No angular coordinates eliminated.
    e01=x*y*w*w
    e0i=x*s*s
    e0j=x
    e1i=y*(s*s+d*d*w*w-2*d*s*w*A)
    e1j=y*(1-2*j*w*B+j*j*w*w)
    eij=d*d+j*j*s*s-2*d*s*j*C
    assert eij==a*a*j*j*(r*r+t*t-2*r*t*C)
    assert e0i+e0j+eij==x*(1+a*a*r*r)+a*a*j*j*(r*r+t*t-2*r*t*C)
    e01i=(x+y)*a*a*(r*r+w*w)+y*a*a*(j*j*t*t*w*w-2*j*t*r*w*A)
    assert (e01+e0i+e1i-e01i)%rel==0
    B0=1+s*s+y*w*w
    B1=x*w*w+s*s+d*d*w*w-2*d*s*w*A+1+j*j*w*w-2*j*w*B
    assert B0*x==e01+e0i+e0j
    assert B1*y==e01+e1i+e1j
    direct=e01+e0i+e0j+e1i+e1j+eij
    dot=j*j+(d*s)**2+(y*w)**2+2*(j*d*s*C+j*y*w*B+d*s*y*w*A)
    assert direct==D*B0-dot
    print('Verified RR soft Gram identities with three independent inner products.')

def beta():
    import mpmath as mp
    mp.mp.dps=44
    err=0
    for d,l,A,C,sigma in [(2,3,1,7,'1.25'),(1,1,2,5,'0.8'),(5,4,8,11,'1.13')]:
        sigma=mp.mpf(sigma);x=mp.mpf(A)/C
        direct=mp.quad(lambda s:s**(d-1)*(1-s)**(l-1)*(s*(s*A+(1-s)*C))**sigma,[0,1])
        H=0
        for k in range(l):
            p=d+k+sigma
            tail=mp.quad(lambda t:t**sigma*(1-x*t)**(p-1),[0,1])
            H+=(-1)**k*mp.binomial(l-1,k)*C**sigma*(1-x)**(-p)*(mp.beta(p,1+sigma)-x**(1+sigma)*tail)
        err=max(err,abs(direct-H))
    assert err<mp.mpf('1e-35')
    print('Independent incomplete-Beta check, maximum absolute error',mp.nstr(err,5))

def vv_letters():
    import sympy as s
    from itertools import combinations
    u=s.symbols('u')
    z=4*u**2/(1+u**2)**2
    v=s.I*(1-u**2)/(2*u)
    p=[0,1,1/z,1+v,1-v,(1+u**2)/2]
    f=[a-b for a,b in combinations(p,2)]
    for a in (u**2,(1-u**2)/2):
        f.extend((a,1-a))
    for q in f:
        for a in s.fraction(s.cancel(q)):
            h=s.Poly(a,u,extension=s.I)
            assert not h.is_zero
            for c in [0,1,-1,s.I,-s.I]:
                m=s.Poly(u-c,u,extension=s.I)
                while not h.rem(m):h=h.exquo(m)
            assert h.degree()==0
    print('Verified all VV moving pole, endpoint and boundary differences over Q(i).')

if __name__=='__main__':
    angular();beta();vv_letters();certificates()

