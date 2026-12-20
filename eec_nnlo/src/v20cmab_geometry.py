"""Joint mass, spin and real-emission charts for the C observable."""
from v20ab_rrfan import F,standard,refine,det,dot,order
from itertools import product
from fractions import Fraction
from math import prod
import numpy as np
from pathlib import Path
import json
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
RDIR=ROOT/'build/v20cmab'
def coord(bits):
    n=len(bits);I=standard(n);one=F(((0,)*n,))
    y=[(one,F((v,)))if b else(F((v,)),one) for b,v in zip(bits,I)]
    if n==3:y.append((one,one))
    return y
def kinematics(y):
    (g,d),(r,o),(t,s),(l,h)=y
    u=t*t*g;S=s*(s+t*d)
    a=t*(g+d*r);b=t*(g+d*o)
    A=t*(g*s+d*r);B=t*(g*s+d*o)
    X=s+t*d*r;Y=s+t*d*o
    G=t*t*d*d*r*o
    return a,b,A,B,X,Y,G,S,u
def atoms(kind,bits):
    y=coord(bits);(g,d),(r,o),(t,s),(l,h)=y
    a,b,A,B,X,Y,G,S,u=kinematics(y)
    K=dict(a=a,b=b,A=A,B=B,X=X,Y=Y,G=G,S=S,u=u,g=g,s=s,R=s+t*d,t=t,l=l,h=h)
    p={}
    if kind=='P':
        m=u;u=m*l
        Z=m*S/(A*B);z1=G/(A*B)
        U=u+A;V=u+B
        L26=u+B*(l+h*z1);L53=u+A*(l+h*z1)
        H=l+h*(A+B+S);L=l+h*S;D4=l*H+h*S
        M3=U+l*a;M6=V+l*b;M4=H+L
        D3=U*l*a;D6=V*l*b
        C36=l*a*V+l*b*U+h*h*m*S
        C34=l*a*H+U*L+h*h*m*S
        L54=l+h*(B+S+A*z1)
        K.update(au=U,bu=V,m3=M3,m6=M6,m4=M4,d3=D3,d4=D4,d6=D6,C36=C36,C34=C34,L26=L26,L53=L53,L54=L54)
        p.update(Z=Z,S3=D3/M3**2,S6=D6/M6**2,S4=D4/M4**2,J36=D3*D6/C36**2,J34=D3*D4/C34**2,L26=L26**2/D6,L53=L53**2/D3,L54=L54**2/D4)
    if kind in ('q','g'):
        if kind=='g':l,h=h,l
        c=B+l*A
        md=u+c;me=md+h*(A+S)
        v=b+l*X
        dd=u*v;de=u+h*A
        co=u*u+u*c+B*B+(l*A)**2+l*G+h*A*md+h*S*b
        K.update(md=md,me=me,V=v,dD=dd,dE=de,co=co)
        p.update(L24=a*a/de,L26=b*b/dd,S4=de/me**2,S6=dd/md**2,J4161=dd*de/co**2)
        if kind=='g':
            cs=dd+h*A*md+h*S*(u+l*A)
            L23=u+l*A;L27=b+h*X
            K.update(cs=cs,L23=L23,L27=L27)
            p.update(L23=L23**2/dd,L27=L27**2/de,J3141=dd*de/cs**2)
    return K,p,u
@lru_cache(None)
def charts(kind):
    n=3 if kind in ('H','T')else 4
    out=[]
    for bits in product(range(2),repeat=n):
        K,p,u=atoms(kind,bits)
        faces=sorted({v.num for v in K.values()if len(v.num)>1},key=lambda m:(len(m),m))
        charts=[standard(n)]
        for f in faces:charts=[m for h in charts for m in refine(f,h)]
        assert sum(Fraction(det(M),prod(sum(v)for v in M))for M in charts)==1
        for M in charts:
            rate={k:tuple(t.val(v)for v in M)for k,t in {**K,**p}.items()}
            for k in p:
                if k.startswith(('S','J')):assert min(rate[k])>=0
            mass=tuple(u.val(v)for v in M)
            out.append((bits,M,mass,rate))
    return out
@lru_cache(None)
def data(tag):
    db=json.loads((RDIR/(tag+'_meta.json')).read_text())
    with np.load(RDIR/(tag+'.npz'))as w:
        return {k:(np.asarray(w[k][:,:4],dtype=np.int32),w[k][:,4],v) for k,v in db.items()}
def scaled(eta,expo):
    ret=1
    for j,a in enumerate(expo):
        if a:
            x=eta[j]**int(a)
            ret=ret*x.reshape((1,)*j+(-1,)+(1,)*(len(eta)-1-j))
    return ret
def poly(A,bits,M,eta):
    e,c,d=A
    n=len(bits)
    b=np.asarray(bits,dtype=np.int32)
    u=(e[:,:n]*(1-2*b)+b*np.array(d['deg'][:n],dtype=np.int32))@np.asarray(M,dtype=np.int32).T
    lo=u.min(axis=0);u=u-lo
    shape=u.max(0)+1
    p=np.argsort(-shape)
    v=np.zeros(shape[p],dtype=np.float64)
    assert v.nbytes<130_000_000
    v[tuple(u[:,p].T)]=c
    for k in p:
        m=len(eta[k])
        x=eta[k][:,None]**np.arange(shape[k])[None,:]
        a=x@v.reshape(shape[k],-1)
        v=np.ascontiguousarray(a.reshape((m,)+v.shape[1:]).transpose(*range(1,n),0))
    return v.transpose(np.argsort(p))*(scaled(eta,lo)/d['scale'])
class Grid:
    def __init__(self,z,n,scale=1,power=1,tile=None):
        self.bits,self.M,self.mass,self.rate=z
        self.d=len(self.bits)
        self.n=tuple(map(int,np.broadcast_to(n,(self.d,))))
        self.whole=self.n
        self.tile=tile
        self.scale=np.broadcast_to(scale,(self.d,))
        self.power=np.broadcast_to(power,(self.d,))
        self.x=[];self.eta=[];jac=det(self.M)
        for j,(m,b,p)in enumerate(zip(self.n,self.scale,self.power)):
            x=np.sin(np.pi*(np.arange(m)+.5)/(2*m))**2
            if tile and j==tile[0]:x=x[tile[1]]
            h=b+(1-b)*x
            self.x.append(x);self.eta.append((x/h)**p)
            jac=jac*(p*b/(h*x)).reshape((1,)*j+(-1,)+(1,)*(self.d-1-j))
        self.n=tuple(map(len,self.x))
        self.y=[];self.den=[]
        for b,col in zip(self.bits,zip(*self.M)):
            u=scaled(self.eta,col);v=1+u
            jac=jac*u/v**2
            self.y.append((1/v,u/v)if b else(u/v,1/v))
            self.den.append(v)
        if self.d==3:self.y.append((1,1))
        self.a,self.b,self.A,self.B,self.X,self.Y,self.G,self.S,self.u=kinematics(self.y)
        self.J=jac
    def col(self,tag):
        tab=data(tag)
        vals={}
        def get(k):
            if k not in vals:
                d=tab[k][2]
                v=poly(tab[k],self.bits,self.M,self.eta)
                v/=prod(t**int(i)for t,i in zip(self.den,d['deg'])if i)
                vals[k]=v
            return vals[k]
        for k,(_,_,d)in tab.items():
            if 'den'not in d:continue
            val=get(k)
            for f,p in d['den']:val/=get(f)**p
            yield k,val/d['factor']
            del vals[k]
if __name__=='__main__':
    for k in ('H','P','q','g'):
        C=charts(k)
        print(k,len(C),max(sum(v)for z,M,*a in C for v in M))


