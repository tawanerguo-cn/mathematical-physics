"""Exact projection of the integrated angular kernel onto the nine v-dependent letters."""
from v8alphabet import *
from v8trace import canonical
from functools import lru_cache
def up(p):return R.from_dict({(j,0,0):a for j,a in enumerate(p.coeffs()) if a})
def in_t(p):return R.from_dict({(0,0,j):a for j,a in enumerate(p.coeffs()) if a})
def collect(p):
    n=int(p.degrees()[2]);rows=[{} for _ in range(n+1)]
    for i,j,vv in terms(p):rows[j][i]=vv
    return [P([r.get(i,0) for i in range(max(r,default=-1)+1)]) for r in rows]
class Field:
    def __init__(self,f):
        self.f=f
        self.co=collect(f)
        self.degree=len(self.co)-1;self.a=self.co[-1]
        self.aa=up(self.a)
    @lru_cache(None)
    def apow(self,i):return self.a**i
    def rem(self,p,k=None):
        # return lc(f)^k p reduced mod f
        z=collect(p)
        if k is None:k=len(z)-self.degree
        if not z:return R.constant(0)
        assert k>=len(z)-self.degree
        if self.degree==1:
            u=z[-1]
            for j,c in enumerate(reversed(z[:-1])):u=-u*self.co[0]+c*self.apow(j+1)
            return up(u*self.apow(k-len(z)+1))
        if len(z)==1:return up(z[0]*self.apow(k))
        u,w=z[-2],z[-1]
        for j,c in enumerate(reversed(z[:-2])):
            u,w=c*self.apow(j+1)-w*self.co[0],self.a*u-w*self.co[1]
        return (up(u)+t*up(w))*up(self.apow(k-len(z)+2))
    def divide(self,n,d,A):
        if self.degree==1:
            return canonical(vpol(self.rem(n,2)),vpol(self.rem(d,2)))
        # coefficient of t in n/d in Q(v)[t]/(f)
        u,w=collect(self.rem(n,3));b,c=collect(self.rem(d,3))
        f0,f1,f2=self.co
        # norm(d)=b^2-b*c*f1/f2+c^2*f0/f2. dc-bw with reversed sign
        return canonical((w*b-u*c)*(f1*f1-4*f0*f2)*A, b*b*f2*f2-b*c*f1*f2+c*c*f0*f2)
def single(B,M,W,i,j):
    c,G,h,d,V=curves(W,i);m,r,l=param(W,i,j)
    if i==0:
        f=t*up(l)+up(r-c*l)
        Y=I;A=P([1]);D=P([1])
    else:
        a,b,e=h
        A=a[0]*l-r
        f=up(A*l)*t*t+up(r*r+b[1]*r*l+b[0]*l*l)*t+up(e[1]*r*l+e[0]*l*l)
        Y=-up(l)*t*t+up(2*r+b[1]*l)*t+e[1]*up(l)
        D=l
    # Y = D H_s, A = D a. For a linear pole Y=D=1.
    f=f/up(__import__('functools').reduce(lambda u,v:u.gcd(v),collect(f)))
    assert not B%(f*f)
    Rf=Field(f);rem=Rf.rem
    b=B/(f*f)
    k=46
    b0=rem(b,k);bt=rem(b.derivative(2),k)
    F=in_t(G);F1=F.derivative(2)
    ft=f.derivative(2);ftt=ft.derivative(2)
    u=b0*ft*F
    w=bt*ft*F+b0*(ftt*F+ft*F1/2)
    y=b0**2*ft**3*F*Y
    hmax=max(int(z.degrees()[2]) for z in (u,w,y))
    u,w,y=(rem(z,hmax) for z in (u,w,y))
    out={}
    for col,N in M.items():
        n0=rem(N,k);nt=rem(N.derivative(2),k)
        n=nt*u-n0*w
        # extra factor D in 1/H_s cancels the one in a for quadratic poles.
        a1,b1=Rf.divide(n,y,A)
        out[col]=[arr(a1),arr(b1)]
    log(m,[(len(r)-1,len(l)-1) for r,l in out.values()])
    return str(m),out
def runweights():
    B,M=load();W=Full(sample())
    out={}
    for i in range(3):
        for j in range(3):
            m,row=single(B,M,W,i,j)
            out[m]=row
            with gzip.open(root/'build/v8weights.partial.gz','wt') as f:json.dump(out,f)
    with gzip.open(root/'results/v8weights.json.gz','wt') as f:json.dump(out,f)
    return out
if __name__=='__main__':runweights()
