"""Ordered beta moments for the two-pair chart, with h=b*delta.

All regular Gamma(1+s b) terms and the normalized 3F2 are stripped off
before doing the rational sum.  Two delta poles are stripped explicitly.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_dloop import *
from flint import fmpq_series as Series,ctx
import os
odd=bool(int(os.environ.get('BACKM2_ODD','0')))
suffix='_odd' if odd else ''
M=10
ctx.cap=max(ctx.cap,2*M+2)
z=P([]);o=P([1])
class S:
    """b^v (x + delta*y + delta^2*w), modulo b^(v+M)."""
    __slots__=('v','x','y','w')
    def __init__(self,v,x,y=z,w=z):self.v=v;self.x=x;self.y=y;self.w=w
    def __bool__(self):return bool(self.x or self.y or self.w)
    def __neg__(self):return S(self.v,-self.x,-self.y,-self.w)
    def __add__(a,t):
        if not a:return t
        if not t:return a
        if t.v<a.v:return t+a
        d=t.v-a.v
        if not d:return S(a.v,a.x+t.x,a.y+t.y,a.w+t.w)
        if d>=M:return a
        x=bp(d)
        return S(a.v,a.x+t.x.mul_low(x,M),a.y+t.y.mul_low(x,M),a.w+t.w.mul_low(x,M))
    def __sub__(a,t):return a+(-t)
    def __mul__(a,t):
        if not isinstance(t,S):
            if not t:return null
            if isinstance(t,P):return S(a.v,a.x.mul_low(t,M),a.y.mul_low(t,M),a.w.mul_low(t,M))
            return S(a.v,a.x*t,a.y*t,a.w*t)
        if not a or not t:return null
        v=a.v+t.v
        x=a.x.mul_low(t.x,M)
        if not a.y and not a.w:
            return S(v,x,t.y.mul_low(a.x,M),t.w.mul_low(a.x,M))
        if not t.y and not t.w:
            return S(v,x,a.y.mul_low(t.x,M),a.w.mul_low(t.x,M))
        return S(v,x,a.x.mul_low(t.y,M)+a.y.mul_low(t.x,M),
                 a.x.mul_low(t.w,M)+a.y.mul_low(t.y,M)+a.w.mul_low(t.x,M))
    def scaleh(a,k):
        if not k:return a
        if k==1:return S(a.v+1,z,a.x,a.y)
        if k==2:return S(a.v+2,z,z,a.x)
        return null
    def dump(a):
        assert a.v+M>0 or not a,(a.v,a.x,a.y,a.w)
        return [[i,a.v+j,str(x)]for i,p in enumerate((a.x,a.y,a.w))
                for j,x in enumerate(p.coeffs())if x and a.v+j<=0]

@cache
def bp(k):return P([0]*k+[1])
null=S(0,z);one=S(0,o);delta=S(0,z,o)
@cache
def aff(n,v,w,inv=False):
    """(n+vb+wh)^(+/-1); a pure h pole is multiplied by delta here."""
    if not n:
        if not inv:return S(1,P([v]),P([w]))
        if not v:
            assert w
            return S(-1,P([Q(1,w)]))
        return S(-1,P([Q(1,v)]),P([Q(-w,v*v)]),P([Q(w*w,v**3)]))
    if not inv:return S(0,P([n,v]),P([0,w]))
    u=P(Series([n,v],prec=M).inv().coeffs())
    y=u.mul_low(P([0,-w]),M)
    return S(0,u,u.mul_low(y,M),u.mul_low(y.mul_low(y,M),M))

@cache
def ph(n,v,w=0,inv=False):
    """Gamma(n+vb+wh)/Gamma(1+vb+wh), with pure h poles stripped."""
    if n==1:return one
    if n>1:return ph(n-1,v,w,inv)*aff(n-1,v,w,inv)
    return ph(n+1,v,w,inv)*aff(n,v,w,not inv)

def slopes(sw,flip=0):
    s=-1 if odd else 2*sw-1
    a,b=(-1,s),(3,-1-s)
    return (b,a)if flip else (a,b)

@cache
def ang(sw,d,e):
    return (ph(1+d,2,1-sw)*ph(1+e,1,sw)*ph(-1-d-e,-2,-1)*
            ph(-d,-1,sw-1,True)*ph(-e,0,-sw,True)*ph(2+d+e,3,1,True))

@cache
def ybeta(sw,i,j):
    s=1 if odd else 2*sw-1
    a=ph(i,0,-s)*ph(j,2,s-1)*ph(i+j,2,-1,True)
    return a if i<=0 else a*delta
@cache
def xbeta(sw,flip,i,j):
    a,b=slopes(sw,flip)
    return ph(i,*a)*ph(j,*b)*ph(i+j,2,-1,True)*delta

@cache
def ordered(sw,flip,p,q,c,u):
    """Return delta J with J=B1 R + B2 3F2 S.  The regular Gamma
    signatures B1 and B2 differ; their rational shifts are included here.
    P=p+lambda−b, Q=q+mu+b, C=c+b, D=u−C."""
    X,Y=slopes(sw,flip);A=sw,flip
    if u>1:
        r,t=ordered(*A,p,q,c,u-1)
        w=aff(u-1-c,-1,0)
        return ((r*w+xbeta(*A,p+c,q+u-1-c))*Q(1,u-1),t*w*Q(1,u-1))
    assert u==1
    if c:
        j=c-1 if c>0 else c
        r,t=ordered(*A,p,q,c-1 if c>0 else c+1,1)
        return xbeta(*A,p+j,q-j)*aff(j,1,0,True)-r,-t
    if p>0 or q>0:
        ip=int(p>0);iq=1-ip
        r,t=ordered(*A,p-ip,q-iq,0,1)
        w=aff(p-1,X[0]-1,X[1])if ip else aff(q-1,Y[0]+1,Y[1])
        d=aff(p+q-1,2,-1,True)
        return (r*w+xbeta(*A,p-ip,q+1-iq)*(ip-iq))*d,t*w*d
    if p<0 or q<0:
        ip=int(p<0);iq=1-ip
        r,t=ordered(*A,p+ip,q+iq,0,1)
        w=aff(p,X[0]-1,X[1],True)if ip else aff(q,Y[0]+1,Y[1],True)
        d=aff(p+q,2,-1)
        return (r*d+xbeta(*A,p,q+1)*(iq-ip))*w,t*d*w
    t=ph(0,*X)*ph(0,Y[0]+1,Y[1])*ph(0,3,-1,True)*aff(0,1,0,True)
    return null,t if Y[0]==-1 else t*delta

@cache
def pair(sw,flip,a,f,d,u,i,j):
    assert f>0 and u>0
    v=ph(a,1)*ph(d+f-u,1)*ph(a+d+f-u,2,0,True)
    e=t=null
    for k in range(f):
        c=d+k
        r,y=ordered(sw,flip,i-c,j+c-u,c,u)
        h=(-1)**k*comb(f-1,k)
        e=e+r*h;t=t+y*h
    return v*e,v*t

@lru_cache(30000)
def xloop(sw,a,f,d,L,R,i,j):
    if not L and not R:
        h=ph(a,1)*ph(d,1)*ph(a+d+f,2,0,True)*fac(max(0,f-1))
        return h*xbeta(sw,0,i,j),null,null
    o=t=s=null
    for flip,l,r in [(0,L,R),(1,R,L)]:
        for u in range(1,l+1):
            w=comb(l-u+r-1,l-u)if r else int(u==l)
            if not w:continue
            e,h=pair(sw,flip,d if flip else a,f,a if flip else d,u,j if flip else i,i if flip else j)
            o=o+e*w
            if flip:s=s+h*w
            else:t=t+h*w
    return o,t,s

def evaluate(ix):
    (sw,A,X),rm=geometry()[ix]
    d=defaultdict(lambda:null);cnt=0
    for (c,n,r,k,a,f,h,L,R,x,y,g,e,p,q),w in loadjets(ix):
        u=ang(sw,g,e)
        if not u:continue
        t=ph(k,-1)*ybeta(sw,y,3-n-q-y)*u
        key=c,n,a,f,h,L,R,x,3-n-p-x
        d[key]=d[key]+(t*w).scaleh(r);cnt+=1
    out=defaultdict(lambda:null)
    for (c,n,*v),t in d.items():
        if not t:continue
        for kind,g in enumerate(xloop(sw,*v)):
            if g:
                key=c,n,kind
                out[key]=out[key]+t*g
    return cnt,len(d),[[*key,w.dump()]for key,w in sorted(out.items())if w.dump()]

def target(ix):return dest(f'rat{suffix}_{ix}.json')
def runrat(lo=0,hi=100):
    now=time.perf_counter()
    for ix,((sw,A,X),rm)in enumerate(geometry()):
        if not lo<=ix<hi or target(ix).exists()or not jetfile(ix).exists():continue
        count,size,v=evaluate(ix)
        write(target(ix),dict(ix=ix,sw=sw,A=A,X=X,raw=rm,terms=v))
        print(ix,count,size,len(v),min((j for *_,w in v for d,j,q in w),default=1),round(usage()[1]),round(time.perf_counter()-now,2),flush=True)
if __name__=='__main__':runrat(*map(int,sys.argv[1:]))
