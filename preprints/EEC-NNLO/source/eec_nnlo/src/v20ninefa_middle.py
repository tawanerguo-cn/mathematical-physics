"""Exact simultaneous substitution of the two SS middle numerators before floating evaluation."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20ninefa_nags import P,F,S,FunctionType,Fraction,work,stage,table,coeff,evaluate,time,np,json,prod,usage
from functools import lru_cache


def mapped(f,f3,z):
    a,b=z.numerator,z.denominator
    p,q=P.p,P.q
    C=b-a*p
    g=a*p*(1-p)
    M=b*(1-p)-p*C
    W=a*(p*C+M*q)
    u=f3.n*(f.d//f3.d)
    assert u*f3.d==f3.n*f.d
    x,n=P.integer(f.n)
    y,m=P.integer(u)
    dp=max(int(x.degrees()[1]),int(y.degrees()[1]))
    dq=max(int(x.degrees()[2]),int(y.degrees()[2]))
    def sub(v):
        return P.pull(P.pull(v,1,g,C,dp),2,W,b*C,dq)
    r=sub(x)*C*m+sub(y)*M*n
    v,deg=P.odds(r,False,z)
    scale,den=f.d.factor()
    t=P.xscale(z).denominator**deg[1]*n*m*b**dq
    A=np.zeros(tuple(1+j for j in deg))
    for k,c in v.terms():A[k]=float(c)
    A/=t*float(scale)
    facts=[([[*map(int,k),float(u)]for k,u in h.terms()],int(j))for h,j in den]
    return A,(dp+dq+1,facts)


@lru_cache(1)
def compact(z):
    f=work/f'middle_{int(100*z):02d}.npz'
    if f.exists():
        with np.load(f,allow_pickle=False)as h:
            return {k:(h[k],v)for k,v in json.loads(str(h['metadata'])).items()}
    raw=P.load(stage(False,z))
    D={}
    for name in sorted(set(k for k,i in raw)):
        if raw[name,2].n:
            D[name]=mapped(raw[name,2],raw[name,3],z)
    np.savez_compressed(f,metadata=json.dumps({k:d for k,(_,d)in D.items()}),**{k:v for k,(v,_)in D.items()})
    return D


def middle(gs,br,T,p,q,h,G,W,z):
    assert not gs and br==2
    t=T[None,None,:,None]
    g,w=G[...,None,None],W[...,None,None]
    y=h[None,None,None,:]*(1-t)*(1-t*g)/(1-t*w)
    tags=(t,g,w,y)
    C=z.denominator-z.numerator*p[...,None,None]
    A=p/float(P.xscale(z))
    out={};D={}
    for key,(poly,(cp,den))in compact(z).items():
        f=evaluate(poly,T,A,q,y)/(C**cp)
        for u,n in den:
            k=str(u)
            if k not in D:D[k]=sum(c*prod(x**i for x,i in zip(tags,r)if i)for *r,c in u)
            f=f/(D[k]**n)
        out[key]=f
    return out


def method(func):
    fn=FunctionType(F.density.__code__,dict(F.density.__globals__,coeff=func),'density',F.density.__defaults__)
    env=dict(S.evaluate.__globals__,density=fn)
    alt=FunctionType(S.evaluate.__code__,env,'evaluate',S.evaluate.__defaults__)
    env['evaluate']=alt
    return alt


if __name__=='__main__':
    import sys
    for v in sys.argv[1:]:
        z=Fraction(v)
        start=time.monotonic()
        for n in (12,17,21):
            for f in (method(middle),method(coeff),S.evaluate):
                if f==S.evaluate and z.denominator>4:continue
                a=f(False,2,n,powers=(2,2,2,2),z=z)[1:]
                print(z,n,a,round(time.monotonic()-start,2),usage(),flush=True)
