"""Independent Gauss-Jacobi checks in a convergent dimension.
No tensor or angular kernel is used to generate the reference values.
"""
import numpy as np
from scipy.special import roots_jacobi,beta,gamma
import math,json
from functools import lru_cache
from collections import defaultdict
from v20rec import read,groups,results,edges
from v20rec_kernel import ctx,C,raw,load

def quad(n,a,b,cos=False):
    t,w=roots_jacobi(n,b-1,a-1)
    return (t if cos else (1+t)/2),w/2**(a+b-1)
def grid(*qs):
    x=[t for t,w in qs];ws=[w for t,w in qs]
    return [t.ravel()for t in np.meshgrid(*x,indexing='ij')],np.prod(np.meshgrid(*ws,indexing='ij'),axis=0).ravel()
def pref(h):
    return (math.exp(-3*np.euler_gamma*(h-1))*(gamma(h)/gamma(2*h))**3*beta(2*h,h)/(2*h*beta(h,h)))
def setup(e,rows,h):
    k=next((i for i in (2,3,4) if (29^(1<<i)) in e),2)
    p=[0,1,k]+[i for i in (2,3,4) if i!=k]
    ix=[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
    den=[e.count((1<<i)|(1<<j)) for i,j in (edges[l]for l in ix)]
    coeff=defaultdict(float)
    for c,f,m,a,d in rows:
        v=tuple(int(m[l])-j for l,j in zip(ix,den))
        g=v[0];A=sum(v[1:4]);B=sum(v[4:7]);M=sum(v[7:])-e.count(28)
        flag=int(29^(1<<k) in e)
        coeff[(g,A,B,M,-e.count(29)-flag,-e.count(30),flag),c,v[1:]]+=a/d*(h-1)**f
    return coeff

def direct_internal(h,Z,t,tab,n=4,nw=5,nu=4):
    # e1 in detector plane, q azimuth drawn on the sphere orthogonal to n.
    (w,s,u,Ci,P,T),wt=grid(quad(nw,2*h-2,h-2),quad(n,h-2,h-2),quad(nu,h-1,h),
        quad(n,h-.5,h-.5,True),quad(n,h-.5,h-.5,True),quad(n,h-1,h-1,True))
    wt*=w**2*(1-w)**2*s**2*(1-s)**2*u
    wt/=beta(2*h,h)*beta(h,h)**2*beta(h-.5,h-.5)**2*beta(h-1,h-1)
    c=1-2*u;sn=np.sqrt(1-c**2)
    d=1-2*Z;ss=np.sqrt(1-d*d)
    n1=d*c+ss*sn*Ci
    q0=sn*P
    q1=d*q0+ss*(-c*Ci*P+np.sqrt((1-Ci**2)*(1-P**2))*T)
    # reconstruct all four-vector contractions directly
    E=[w,1-w*s,1-w*(1-s)]
    L=(E[0]**2+E[1]**2-E[2]**2)/(2*E[0])
    V=np.sqrt(np.clip(E[1]**2-L**2,0,None))
    def xyz(Zi,Qi):
        a=E[0]*Zi;b=-L*Zi+V*Qi
        return [(y-v)/2 for y,v in zip(E,(a,b,-a-b))]
    vec=xyz(c,q0)+xyz(n1,q1)+[1-E[2],1-E[1],1-E[0]]
    vals=defaultdict(float)
    flag=next(iter(tab))[0][-1]
    if flag and t is not None:wt/=1-w*(1-t+t*u)
    # evaluate raw integer powers before integration
    @lru_cache(None)
    def av(ix):
        integrand=wt
        for x,i in zip(vec,ix):
            if i:integrand=integrand*x**i
        if flag and t is None:
            return integrand.reshape(nw,n,nu,n,n,n).sum(axis=(1,3,4,5))
        return np.sum(integrand)
    for (key,col,v),f in tab.items():vals[key,col]+=f*av(v)
    return vals

def outer(h,z,n,T):
    # For the moment v is measured in (Q-p1) rest frame.
    if z=='C_parameter':
        (y,t,v),W=grid(quad(n,2*h+1,3*h-3),quad(n,2*h-1,2*h-3),quad(n,h,h))
        D=1-y+y*v
        x=t*D;z=v/D
        W*=D*6*z*(1-z)*(1-y)**3*t**2*(1-t)**3
    else:
        z=float(z)
        (y,t),W=grid(quad(n,2*h+1,4*h-3),quad(n,2*h-1,2*h-3))
        x=t*(1-y)/(1-z*y)
        W*=(z*(1-z))**(h-1)*t**2*(1-y)**4*(1-t)**3/(1-z*y)**(2*h+1)
    g=z*x*y
    A=x-g;B=y-g;M=(1-y)*(1-t)
    Z=g*M/(A*B)
    out=defaultdict(float)
    for (key,c),poly in T.items():
        p,q,r,m,a,d,flag=key
        v=g**p*A**q*B**r*M**m*(1-y)**a*(1-x)**d
        if flag:
            shape=(n,n,n) if len(Z)==n**3 else (n,n)
            poly=poly.reshape((len(poly),1,n,1) if len(shape)==3 else (len(poly),1,n))
            vals=np.polynomial.polynomial.polyval(Z.reshape(shape),poly,tensor=False).ravel()
        else:vals=np.polynomial.polynomial.polyval(Z,poly)
        out[c]+=np.sum(W*v*vals)*pref(h)
    return out
def check_plain(h,allT):
    ctx.prec=240
    points=['0.1','0.5','0.9','C_parameter']
    res={}
    for name in ['plain','mixed5','already_in_v18']:
        vals=raw(C(str(h-1)),load(name),100,points)
        for i in groups[name]:
            setup0=setup(*allT[i],h)
            # angular expansion is a polynomial in Z of degree <=4
            nodes=np.linspace(.05,.95,5)
            val=[direct_internal(h,Z,.5,setup0,4,5,4)for Z in nodes]
            polys={k:np.polynomial.polynomial.polyfit(nodes,[v[k] for v in val],4) for k in val[0]}
            res[i]={}
            for n in [16,32,64]:
                errors=[]
                for z in points:
                    val=outer(h,z,n,polys)
                    for c,v in val.items():
                        ref=float(vals[z][i,c].real.mid())
                        errors.append(abs(v-ref)/(abs(ref)+1e-30))
                res[i][n]=max(errors)
            print(name,i,res[i],flush=True)
    out={'h':h,'angles':points,'test':'direct reconstruction of four-vectors, independent energy and angle integration','max_relative':res}
    (results/'v20rec_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    allT=read(sum(groups.values(),()))
    check_plain(3.37,allT)
