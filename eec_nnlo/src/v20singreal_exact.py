"""Independent exact rational reduction on a projective chart of S^2.
Only the final logarithms use real ball arithmetic. No fitted coefficients.
"""
from v20singreal_gen import compile_graphs,ROOT
from flint import fmpq as Q, fmpq_mat, arb, arb_series, ctx
from itertools import combinations
from math import prod
import json
def scale(x,t):return tuple(a*t for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def norm(x):return dot(x,x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def cross(x,y):return tuple(x[j]*y[k]-x[k]*y[j] for j,k in [(1,2),(2,0),(0,1)])
def st(x,y):return scale((2*x,2*y,1-x*x-y*y),1/(1+x*x+y*y))
O=(Q(0),)*3
E=tuple(tuple(Q(i==j)for j in range(3))for i in range(3))
def kinematics(z,b,kx,ky,L,r,axis=None):
    A=E[2];K=st(kx,ky) if axis is None else axis;B=st(b,Q(0));P=b*b*(1-z)/z
    H=1-P;e=1-L*L;d=1-z*H
    F=(1+r)*(1+d*r);U=d*H*r/(1+d*r);W=H/(1+r);S=z*H*H*r/F
    s=[None]*16
    def leg(X,a,j,h):
        x=dot(X,K);q=e*(1-x)/2;t=add(scale(sub(X,scale(K,x)),L),scale(K,x+q))
        s[j]=(a*(1-q)/2,scale(t,-a/2));s[j+1]=(a*(1-q)/2,scale(t,a/2))
        s[j+2]=(a*q,O)
        s[h]=(a/2,scale(X,-a/2));s[h+1]=(a/2,scale(X,a/2))
    leg(A,U,1,11);leg(B,W,4,13)
    s[0]=s[10]=(S,O);s[15]=(P,O);s[7]=(P*L*L,O)
    s[8]=(P*e/2,scale(K,-P*e/2));s[9]=(P*e/2,scale(K,P*e/2))
    return s,H**5*P*e*r*r/(128*F**3)
class Y:
    d=Q(0)
    def __init__(self,a=0,b=0):self.a,self.b=a if isinstance(a,arb_series)else Q(a),b if isinstance(b,arb_series)else Q(b)
    def __add__(x,y):
        if isinstance(y,Y):return Y(x.a+y.a,x.b+y.b)
        return Y(x.a+y,x.b)
    __radd__=__add__
    def __neg__(x):return Y(-x.a,-x.b)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if isinstance(y,Y):return Y(x.a*y.a+x.b*y.b*x.d,x.a*y.b+x.b*y.a)
        return Y(x.a*y,x.b*y)
    __rmul__=__mul__
    def __truediv__(x,y):
        if isinstance(y,Y):return x*Y(y.a,-y.b)/(y.a**2-y.b**2*y.d)
        return Y(x.a/y,x.b/y)
def point(x,y,t):
    Y.d=t
    return tuple(Y(a,b)for a,b in zip(x,y))
def interp(data):
    n=len(data)
    M=fmpq_mat([[i**j for j in range(n)]for i in range(1,n+1)])
    if isinstance(data[0],arb_series):
        A=M.inv()
        return [sum(data[j]*A[i,j]for j in range(n))for i in range(n)]+[Q(0)]*(4-n)
    a=M.solve(fmpq_mat([[x]for x in data]))
    return [a[i,0]for i in range(n)]+[Q(0)]*(4-n)
def harmonic(x,y,v):
    a,b,c=v
    return a*x+b*(x*x-y)+c*x*(x*x-3*y)
class Full:
    def __init__(self,data,ch):
        s,wt=data;g=compile_graphs(ch);self.g=g
        self.f=[(dot(k,[a for a,b in s]),tuple(dot(k,[b[i]for a,b in s])for i in range(3)))for k in g['vec']]
        self.n=[scale(self.f[i][1],-1/self.f[i][0])for i in g['id']]
        self.m=len(self.n)
        self.d=[1-norm(n)for n in self.n]
        self.formal=any(isinstance(x,arb_series) for x in self.d)
        if not self.formal:assert [int(not d)for d in self.d]==g['null']
        self.rows=[(m,wt*(4 if ch else 2)/prod(self.f[i][0]for i in ids),g['mon'][lo:hi])
                     for lo,hi,m,*ids in g['rows']]
        self.pairs={};self.single={}
    def value(self,p,req=0):
        y=[dot(p,b)+a for a,b in self.f];l=[1-dot(p,n)for n in self.n]
        u=0
        for m,a,ts in self.rows:
            if m&req!=req:continue
            v=sum(y[h]*y[i]*y[j]*y[k]*b for b,h,i,j,k in ts)
            t=prod(l[j]for j in range(self.m)if (m^req)>>j&1)
            u+=v*a/t
        return u
    def couple(self,i,j):
        if not any((m>>i)&(m>>j)&1 for m,a,t in self.rows):return
        x,y=self.n[i],self.n[j]
        v=cross(x,y)
        if (self.g['names'][i]&51)==(self.g['names'][j]&51):
            if not self.formal:assert x==scale(y,-1)
            return
        u=scale(cross(sub(y,x),v),1/norm(v))
        if not self.formal:assert dot(x,u)==dot(y,u)==1
        p=point(u,v,(1-norm(u))/norm(v))
        z=self.value(p,(1<<i)|(1<<j))
        self.pairs[i,j]=(z.a,scale(v,z.b/norm(v)))
    def residue(self,i):
        n=self.n[i];k=norm(n)
        u=cross(n,(Q(47),Q(19),Q(37)));v=cross(n,u)
        c=norm(u)*(1-1/k)
        ts=[];ds=[]
        p=self.g['degrees'][i]
        for t0 in range(1,p+2):
            t=Q(t0)
            x=add(scale(n,1/k),scale(u,t/norm(u)))
            h=point(x,scale(v,1/norm(v)),k*(c-t*t))
            z=self.value(h,1<<i)
            for (j,l),(a,b)in self.pairs.items():
                if i in (j,l):
                    z-=(dot(h,b)+a)/(1-dot(h,self.n[i^j^l]))
            ts.append(z.a);ds.append(z.b)
        a,b,e,h=interp(ts);f,g,j,k0=interp(ds)
        if not self.formal:assert k0==0 and not any([f,g,j][p:])
        self.single[i]=(a+c*e/2,(b+3*c*h/4,e/2,h/4),(f+c*j/4,g/2,j/4),u,v)
    def remainder(self,p):
        r=self.value(p);l=[1-dot(p,n)for n in self.n]
        for (i,j),(a,b)in self.pairs.items():r-=(a+dot(b,p))/(l[i]*l[j])
        for i,(a,coeff,odd,u,v)in self.single.items():
            x,y=dot(p,u),dot(p,v);t=y*y/norm(self.n[i])
            r-=(a+harmonic(x,t,coeff)+y*(odd[0]+2*x*odd[1]+(3*x*x-t)*odd[2]))/l[i]
        return r
    def reduce(self):
        for i,j in combinations(range(self.m),2):self.couple(i,j)
        for i in range(self.m):self.residue(i)
        for i,d in enumerate(self.d):
            if d:continue
            col=self.single[i][0]
            for (j,k),(a,b)in self.pairs.items():
                if i in (j,k):col+=a/(1-dot(self.n[j],self.n[k]))
            assert col==0
        def octa(dirs):
            return sum(self.remainder(scale(p,t))for p in dirs for t in [-1,1])/6
        W=(Q(3),Q(1),Q(5))
        V=(Q(2),Q(9),Q(11))
        self.constant=octa([sub(p,scale(V,2*dot(V,p)/norm(V)))for p in E])
        assert self.constant==octa([sub(p,scale(W,2*dot(W,p)/norm(W)))for p in E])
    def scalar(self):
        v=arb(self.constant)
        for (i,j),(a,b)in self.pairs.items():
            A,B=self.d[i],self.d[j];D=arb(1-dot(self.n[i],self.n[j]))
            if not A and not B:J=(D/2).log()/D
            elif not A or not B:J=(D/arb(A+B).sqrt()).log()/D
            else:
                d=arb(A*B);s=(D*D-d).sqrt()
                J=((D+s)/d.sqrt()).log()/s
            v+=J*a
        for i,d in enumerate(self.d):
            if d:
                r=arb(1-d).sqrt()
                v+=self.single[i][0]*((1+r)/(1-r)).log()/(2*r)
        return v
    def record(self):
        self.reduce()
        return dict(masks=self.g['names'],d=list(map(str,self.d)),constant=str(self.constant),
                    singles=[str(self.single[i][0])for i in range(self.m)],
                    pairs=[[i,j,str(a),str(1-dot(self.n[i],self.n[j]))]for(i,j),(a,b)in self.pairs.items()],
                    null_identities=self.d.count(Q(0)),two_octahedra=True,result=str(self.scalar()))
def run():
    ctx.dps=73
    z,b,kx,ky,L,r=map(Q,['1/2','7/17','1/2','1/2','3/5','34/39'])
    data=kinematics(z,b,kx,ky,L,r)
    sample={'z':str(z),'b':str(b),'kx':str(kx),'ky':str(ky),'L':str(L),'r':str(r),'measure':'dP d(L^2) dr dOmega_K/(4pi)'}
    for j,ch in enumerate(['same','cross','qg']):
        f=Full(data,j);sample[ch]=f.record()
        print(ch,sample[ch]['result'],flush=True)
    (ROOT/'results/v20singreal_exact.json').write_text(json.dumps(sample,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    from v20singreal import guard
    guard()
    run()
