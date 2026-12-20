"""Exact integration of the soft-gluon sphere for a rational massless four-event.
The remaining variable x enters the masters via rational functions and binary quadrics.
"""
from v20cms_sphere import graph,ROOT
from v20singreal_exact import Q,st,add,sub,scale,norm,dot,cross,O
from singlet_born import Gs
from flint import fmpq_poly as Poly,arb,arb_series,ctx
from itertools import combinations
from math import prod
from functools import lru_cache
import json,time
X=Poly([0,1]);I=Poly([1]);A=1-X
def poly(x):return x if isinstance(x,Poly)else Poly([x])
def Div(p,q):
    r,h=divmod(p,q)
    assert not h
    return r
class R:
    __slots__=('n','d')
    def __init__(self,n,d=I):
        n,d=poly(n),poly(d)
        assert d
        if not n:self.n,self.d=Poly([]),I;return
        if d.degree()==0:self.n,self.d=n/d[0],I;return
        g=n.gcd(d)
        q=Div(d,g);a=q[0]if q[0]else q[q.degree()]
        self.n,self.d=Div(n,g)/a,q/a
    def __neg__(self):return R(-self.n,self.d)
    def __add__(self,o):
        if not isinstance(o,R):return R(self.n+self.d*o,self.d)
        if not self.n:return o
        if not o.n:return self
        g=self.d.gcd(o.d);a=Div(self.d,g);b=Div(o.d,g)
        return R(self.n*b+o.n*a,self.d*b)
    __radd__=__add__
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if isinstance(o,R):return R(self.n*o.n,self.d*o.d)
        return R(self.n*o,self.d)
    __rmul__=__mul__
    def __truediv__(self,o):
        if isinstance(o,R):return R(self.n*o.d,self.d*o.n)
        return R(self.n,self.d*o)
    def __bool__(self):return bool(self.n)
    def __call__(self,x):return self.n(x)/self.d(x)
    def fmt(self):
        return [[str(t)for t in p.coeffs()]for p in (self.n,self.d)]
class Z:
    """U + V sqrt(eta). Only the final quotient enters Q(x)."""
    __slots__=('u','v')
    eta=None
    def __init__(self,u=0,v=0):self.u=poly(u);self.v=poly(v)
    def __add__(s,t):
        if isinstance(t,Z):return Z(s.u+t.u,s.v+t.v)
        return Z(s.u+t,s.v)
    __radd__=__add__
    def __neg__(s):return Z(-s.u,-s.v)
    def __sub__(s,t):return s+(-t)
    def __rsub__(s,t):return -s+t
    def __mul__(s,t):
        if isinstance(t,Z):return Z(s.u*t.u+s.v*t.v*s.eta,s.u*t.v+s.v*t.u)
        return Z(s.u*t,s.v*t)
    __rmul__=__mul__
    def parts(s,t):
        n=t.u*t.u-t.v*t.v*s.eta
        assert n
        return R(s.u*t.u-s.v*t.v*s.eta,n),R(s.v*t.u-s.u*t.v,n)
def point():
    z,b,L,r=Q(1,2),Q(7,17),Q(7,17),Q(34,39)
    P=L*L;H=1-P;d=1-z*H
    U=d*H*r/(1+d*r);W=H/(1+r)
    C=st(Q(1,3),Q(1,2))
    axes=[(Q(0),Q(0),Q(1)),st(b,Q(0)),C,scale(C,-1)]
    en=[U/(2*L),W/(2*L),L/2,L/2]
    vec=[scale(v,t)for v,t in zip(axes,en)]
    h=sum(en);q=tuple(map(sum,zip(*vec)))
    assert h*h-norm(q)==1
    pt=[(h*t-dot(q,v),*add(v,scale(q,dot(q,v)/(1+h)-t)))for t,v in zip(en,vec)]
    assert all(p[0]*p[0]==norm(p[1:])for p in pt)
    assert tuple(map(sum,zip(*pt)))==(1,0,0,0)
    return pt
def polyvec(x):return tuple(poly(t)for t in x)
class Angular:
    def __init__(self,p):
        self.p=p
        E=self.E=[2*v[0]for v in p]
        u=self.u=[v[1:]for v in p]
        s=self.s={(i,j):E[i]*E[j]/2-2*dot(u[i],u[j])for i,j in combinations(range(4),2)}
        self.G=Gs(*list(s.values()))
        self.W=3*sum(a*(1-a/(E[i]*E[j]))for (i,j),a in s.items())
        self.cross=s[0,2]*s[1,3]/(s[0,3]*s[1,2])
        graph0=self.graph=graph()
        f=[]
        for i,j in combinations(range(5),2):
            if j==4:f.append((X*(E[i]/2),u[i]))
            else:f.append((A*s[i,j],O))
        f.extend(((1-X/2)*E[i],u[i])for i in range(4));f.extend([(X*0,O)]*2)
        self.forms=[(sum(k*a for k,(a,y)in zip(v,f)),tuple(sum(k*y[i]for k,(a,y)in zip(v,f))for i in range(3)))for v in graph0['vec']]
        self.m=[self.forms[i]for i in graph0['id']]
        self.d=[a*a-X**2*norm(v)for a,v in self.m]
        self.null=[not t for t in self.d]
        assert self.null==graph0['null']
        self.pairs={};self.singles={};self.times=[]
    def D(self,i,j):
        a,u=self.m[i];b,v=self.m[j]
        return a*b-X**2*dot(u,v)
    def eval(self,q,v,d,req):
        Z.eta=d
        g=self.graph
        f=[Z(a-dot(q,u),-dot(v,u))for a,u in self.forms]
        omitted={g['id'][i]for i in range(14)if req>>i&1}
        graph_req=req&1023;energy_req=req>>10
        common={k for row in g['rows']if (row[2]&graph_req)==graph_req for k in row[3:]}
        if not common:return R(0),R(0)
        assert not common.intersection(g['id'][10:])
        num=Z()
        for lo,hi,m,*ids in g['rows']:
            if m&graph_req!=graph_req:continue
            assert len(set(ids))==len(ids)
            z=Z()
            for c,i,j,k,l in g['mon'][lo:hi]:
                z+=((f[i]*f[j])*(f[k]*f[l]))*c
            for k in common-set(ids):z*=f[k]
            num+=z
        en=g['id'][10:];weight=Z()
        def missing(m):
            return prod((f[en[i]]for i in range(4)if not (m>>i&1)),start=Z(1))
        if not energy_req:weight=missing(0)*2
        for i in range(4):
            if not energy_req&~(1<<i):weight-=missing(1<<i)*(A*self.E[i]**2)
        for (i,j),s in self.s.items():
            m=(1<<i)|(1<<j)
            if not energy_req&~m:weight-=missing(m)*(A*X*s*s)
        den=prod((f[i]for i in (common|set(en))-omitted),start=Z(1))
        return (num*weight*(3*A**3/64)).parts(den)
    def pair(self,i,j):
        a,u=self.m[i];b,v=self.m[j];n=cross(u,v);nn=norm(n)
        if not nn:return
        bits=((1<<i)|(1<<j))&1023
        if not any((row[2]&bits)==bits for row in self.graph['rows']):return
        q=scale(add(scale(cross(v,n),a),scale(cross(n,u),b)),1/nn)
        assert dot(q,u)==a and dot(q,v)==b
        d=(X*X-norm(q))/nn
        h,k=self.eval(q,n,d,(1<<i)|(1<<j))
        if h or k:self.pairs[i,j]=(h,k/nn,n)
        delta=self.D(i,j)**2-self.d[i]*self.d[j]
        assert delta==-X**2*d*nn*nn
    def single(self,i,star):
        a,u=self.m[i];l=norm(u)
        q=scale(u,a/l)
        v=sub(star,scale(u,dot(u,star)/l))
        d=(X*X-norm(q))/norm(v)
        even,odd=self.eval(q,v,d,1<<i)
        for (j,k),(h,b,n)in self.pairs.items():
            if i not in (j,k):continue
            t,w=self.m[i^j^k];x=t-dot(w,q);y=-dot(w,v)
            # q parallel to u, hence this odd normal has zero projection on q.
            assert not dot(q,n)
            c=b*dot(v,n);z=x*x-d*y*y
            even-=(h*x-c*(d*y))/z
            odd-=(c*x-h*y)/z
        if self.null[i]:
            assert not (even+sum(h*a/self.D(j,k)for (j,k),(h,b,n)in self.pairs.items()if i in (j,k)))
        return even,odd
    def project(self,star):
        assert norm(star)==1
        q=scale(star,X)
        c,h=self.eval(q,O,X*0,0)
        assert not h
        for i in range(len(self.m)):
            e,b=self.single(i,star)
            if i in self.singles:assert not(self.singles[i]-e)
            self.singles[i]=e
            c-=(e+b*X)/(self.m[i][0]-dot(self.m[i][1],q))
        for (i,j),(h,b,n)in self.pairs.items():
            c-=(h+b*dot(q,n))/((self.m[i][0]-dot(self.m[i][1],q))*(self.m[j][0]-dot(self.m[j][1],q)))
        return c
    def reduce(self,verify=True):
        t=time.time()
        for i,j in combinations(range(len(self.m)),2):self.pair(i,j)
        self.times.append(time.time()-t)
        print('pairs',len(self.pairs),self.times,flush=True)
        self.constant=self.project(st(Q(1,7),Q(2,5)))
        self.times.append(time.time()-t)
        if verify:assert not (self.constant-self.project(st(Q(-3,7),Q(2,3))))
        self.times.append(time.time()-t)
        print('full',self.times,flush=True)
    def record(self):
        return dict(momenta=[[str(q)for q in p]for p in self.p],forms=[[[str(t)for t in a.coeffs()],[str(t)for t in v]]for a,v in self.m],
             coefficients=dict(regular=self.constant.fmt(),single=[self.singles[i].fmt()for i in range(len(self.m))],
                               pair=[[i,j,h.fmt()]for(i,j),(h,b,n)in self.pairs.items()]),
             ct_multiplier=str(self.G*self.W/8),cross_ratio=str(self.cross),timing=self.times)
def run():
    f=Angular(point());f.reduce()
    data=f.record()
    (ROOT/'results/v20cms_exact.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    from v20cms import guard
    guard();run()
