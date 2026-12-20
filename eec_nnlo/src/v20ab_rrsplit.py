"""Constructive real-domain cuts for the logarithmic branches of sphere moments."""
from v20ab_rrnode import atlas,ROOT,arb,ctx,json
from itertools import product

class Pos:
    """F = x**p * f with l <= f <= h on the unit cube. All endpoints use Arb."""
    def __init__(self,p,l,h=None):
        self.p=p
        self.l=l if isinstance(l,arb) else arb(l)
        self.h=self.l if h is None else h if isinstance(h,arb) else arb(h)
    def const(self,a):return a if isinstance(a,Pos) else Pos((0,)*len(self.p),a)
    def __mul__(self,b):
        b=self.const(b)
        return Pos(tuple(x+y for x,y in zip(self.p,b.p)),self.l*b.l,self.h*b.h)
    __rmul__=__mul__
    def __add__(self,b):
        b=self.const(b)
        p=tuple(min(x,y) for x,y in zip(self.p,b.p))
        return Pos(p,(self.l if self.p==p else arb(0))+(b.l if b.p==p else 0),self.h+b.h)
    __radd__=__add__
    def __truediv__(self,b):
        b=self.const(b)
        assert b.l>0
        return Pos(tuple(x-y for x,y in zip(self.p,b.p)),self.l/b.h,self.h/b.l)
    def __pow__(self,k):return Pos(tuple(x*k for x in self.p),self.l**k,self.h**k)

def bounds(kind,z,bits,M):
    z=arb(str(z));e=1-z
    q=1/(1+e.sqrt())
    zero=(0,)*len(bits)
    a=arb(1)/2
    V=lambda c,d:Pos(zero,c,d)
    u0=V(a,1)
    h=lambda i:Pos(tuple(v[i] for v in M),a)
    p=[(u0,h(i)) if b else (h(i),u0) for i,b in enumerate(bits)]
    X=Pos(tuple(v[0] for v in M),q)
    Y=V(q,1)
    g=X*Y*z
    d=V(2*(1-q),1)
    R=d
    chi={}
    if kind in ('PP','PG','GP'):
        _,(t,s),(h,r)=p
        W=g*t*t
        m=s*R
        A=t*X*V(e,1);B=t*Y*V(e,1)
        if kind=='GP':A,B=B,A
        u=h*m
        a=m+A;b=m+B
        d3=h*a*(u+A)
        mu3=u+(1+h)*A/2
        chi['3']=d3/mu3**2
        if kind=='PP':
            d6=h*b*(u+B)
            mu6=u+(1+h)*B/2
            c=(h*a*(u+B)+h*b*(u+A)+r*r*m*W)/2
            chi['6']=d6/mu6**2
            chi['36']=d3*d6/c**2
        else:
            hi=h+r*(A+B+W);lo=h+r*W
            mu4=(hi+lo)/2
            d4=h*hi+r*W
            c=(h*a*hi+(u+A)*lo+r*r*m*W)/2
            chi['4']=d4/mu4**2
            chi['34']=d3*d4/c**2
        return chi
    if kind=='PS':
        (w,ow),(v,ov),(t,s),l=p
        g=w*v;R=s+t*(ow+w*ov)
        A=w+ow*ov*z
        B=ow*(e+v*z)
        C=ov*(z+w*e)
        D=s+t*B
        u=t*t*g;S=s*R
        alpha=t*S*A/D
        beta=t*(B*(s+t*R)+s*s*g)/D
        delta=t*t*S*C*B/D**2
    else:
        _,(r,_),(t,s),l=p
        S=s*R
        u=t*t*g
        alpha=t*(g*s+d*r)
        beta=t*(g*s+d*u0)
        delta=t*t*d*d*r*u0
    for j,(v,h) in enumerate([l,l[::-1]] if kind=='PS' else [l]):
        k=str(j)+'_'
        c=beta+v*alpha;y=h*S
        mD=u+c/2
        mE=u+h*alpha+(c+y)/2
        dD=u*(u+c+S*v)
        dE=u+h*alpha
        same=dD+h*alpha*mD+y*(u+v*alpha)/2
        opp=u*u+u*c+(beta*beta+(v*alpha)**2)/2+v*delta+h*alpha*mD+y*(u+beta)/2
        chi[k+'D']=dD/mD**2
        chi[k+'E']=dE/mE**2
        chi[k+'same']=dD*dE/same**2
        chi[k+'opposite']=dD*dE/opp**2
    return chi

def cuts(kind,z,bits,row):
    b=bounds(kind,z,bits,row['M'])
    h=[arb(1)]*len(bits)
    for key,t in b.items():
        assert t.p==tuple(row['chi'][key]),(kind,key,t.p,row)
        assert t.l>0 and t.h.is_finite()
        for i,k in enumerate(t.p):
            if k:
                x=(arb('.4')/t.h)**(arb(1)/k)
                if x<h[i]:h[i]=x.lower()
    for key,t in b.items():
        for i,k in enumerate(t.p):
            if k:assert t.h*h[i]**k<arb('.5')
    return h

def subboxes(kind,z,bits,row):
    choices=[[(arb(0),v)]+([(v,arb(1))] if v<1 else []) for v in cuts(kind,z,bits,row)]
    return product(*choices)

if __name__=='__main__':
    out=[]
    with ctx.workdps(60):
        for z in ['.5','.01','.99']:
            for k,group in atlas().items():
                raw=[cuts(k,z,r['bits'],row) for r in group['data'] for row in r['charts']]
                n=sum(2**sum(int(x<1) for x in h) for h in raw)
                low=min(min(h) for h in raw)
                print(z,k,len(raw),n,low.str(6),flush=True)
                out.append(dict(z=z,kind=k,charts=len(raw),refined=n,minimum=low.str(12)))
    (ROOT/'results/v20ab_rrsplit.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
