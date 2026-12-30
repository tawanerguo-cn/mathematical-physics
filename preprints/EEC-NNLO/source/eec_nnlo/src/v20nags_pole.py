"""Independent GS single pole from the fully massless gluon-pair FA tree."""
from v20ab_reduce import C, F, K, Primitive
import v4b_tree as v4
import numpy as np
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from math import prod
from flint import fmpq
class Four(Primitive):
    def pair(self,k,j,l,h):
        if self.lines[k][2] and self.lines[l][2]:
            A=self.origin[k];B=self.origin[l]
            c=A*B-self.sp(self.lines[k][1],self.lines[l][1])
            return K('same' if (k,l)in ((5,9),(9,5),(6,10),(10,6)) else 'opposite')/c
        return super().pair(k,j,l,h)
@lru_cache(None)
def spin(angle=Fraction(1,2)):
    x,y,u,v=map(F,C.gens())
    f=x*y*angle
    X=x-f;Y=y-f
    D=1-x-y+f
    lines={5:(1,(0,1,0),True),6:(1,(X,-1,0),True),9:(2,(0,0,1),True),
           10:(2,(Y,0,-1),True),13:(3,(f,1,1),False),14:(3,(X+Y+f,-1,-1),False)}
    sp=Four(lines,(X/2,Y/2),(X**2/4,(X*Y-2*f*D)/4,Y**2/4),None,None)
    P=K({})
    def pol(p):
        d=defaultdict(dict)
        for (a,b,i,j),c in p.n.terms():d[int(i),int(j)][a,b,0,0]=c
        return {k:F(C.from_dict(n),p.d)for k,n in d.items()}
    for i,d,n,b in v4.rows():
        if i not in (1,2):continue
        p=b.compose(D.n,u.n,v.n,(X-u).n,(Y-v).n,f.n)
        p=F(p)*4**n/f**d.count(12)
        ds=tuple(k for k in d if k!=12)
        P+=sum((sp.get(ds,a,b)*r for (a,b),r in pol(p).items()),K({}))
    out={}
    for k,r in P.d.items():
        name={'L613':'L514','L614':'L513','L1013':'L914','L1014':'L913','S14':'S13'}.get(k,k)
        out[name]=out.get(name,F())+r*x**2*y**2*Fraction(2,3)
    return {k:r for k,r in out.items()if r.n}

def numeric(n,warp=1,angle=.5):
    angle=float(angle)
    x1,w=np.polynomial.legendre.leggauss(n)
    x,z=np.meshgrid((1+x1)/2,(1+x1)/2,indexing='ij')
    if warp>1:
        u=(1+x1)/2
        v=u**warp/(u**warp+(1-u)**warp)
        w=w*warp*v*(1-v)/(u*(1-u))
        x,z=np.meshgrid(v,v,indexing='ij')
    y=(1-x)*z/(1-angle*x)
    f=x*y*angle
    X=x-f;Y=y-f;D=(1-x)*(1-z)
    E=(x+y)/2
    R=np.sqrt(E*E-f)

    # w_{5,13}=f+D*f/X, w_{5,14}=f+X+Y-D*f/X; exchange for 9
    args={'const':1,'same':np.log(f*D/(X*Y)),'opposite':np.log1p(-f*D/(X*Y)),
          'S13':np.log((E+R)**2/f)/(2*R),
          'L513':np.log((f+D*f/X)**2/f),'L514':np.log((f+X+Y-D*f/X)**2/f),
          'L913':np.log((f+D*f/Y)**2/f),'L914':np.log((f+X+Y-D*f/Y)**2/f)}
    def evalp(p):
        return sum(float(t)*x**int(i)*y**int(j)for (i,j,_,_),t in p.terms())
    out=0
    for name,v in spin(Fraction(str(angle))).items():out+=evalp(v.n)/evalp(v.d)*args[name]
    return np.sum((w[:,None]*w[None,:]/4)*(1-x)/(1-angle*x)*out)
if __name__=='__main__':
    for name,v in spin().items():print(name,len(v.n),v.d.factor(),flush=True)
    for n in [16,32,64,96]:print(n,numeric(n,2),numeric(n,3))



