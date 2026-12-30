"""T P(T) at zero for the isolated faces, including an analytic compact Dalitz integral."""
from v13wall import geometry,faces,root,cols,gauss,np,json,shape
import mpmath as mp
from math import comb
def factors(z,v):
    a,b,c,S,L,g=geometry(z,v,0)
    N=lambda a,b,c:2*a+b*b+c*c
    A=v*N(a,c,b)/(6*z*(1-z)*g)+(1-v)*N(b,a,c)/(6*z*g**2)
    B=v*(1-v)*N(c,a,b)/(3*(1-z)*g**2)
    return A,B
def combine(A,B,q,gg,ff):
    return np.stack(np.broadcast_arrays(A*q,A*q+B*gg,0,B*ff,0,0),axis=-1)
def tail(z,v,w):
    w=shape(w)
    Y=np.prod(1-w)/((1-w)*w**2)
    den=w**2*(1-w)
    return combine(*factors(z,v),sum((2/Y-3)/den),sum((2*(1-Y)**2/Y)/den),sum((2-4*Y)/den))
def analytic(z):
    # g in [1-z,1], g^4 f is a polynomial of degree <=7. Exact algebraic interpolation.
    z=mp.mpf(str(z))
    nodes=list(map(mp.mpf,range(1,9)))
    q=1-z
    coeff=mp.inverse(mp.matrix([[x**k for k in range(-4,4)] for x in nodes]))*mp.matrix([factors(z,(x-q)/z)for x in nodes])
    a,b=(mp.matrix([[(1-q**(k+1))/(k+1)/z if k!=-1 else -mp.log(q)/z for k in range(-4,4)]])*coeff).tolist()[0]
    D=lambda k:(mp.log(3)+sum((-1)**j*comb(k,j)*(1-mp.mpf(3)**(-j))/j for j in range(1,k+1)))/2**k
    d=D(1);J=d/4-D(3)/12
    li=lambda x:mp.polylog(2,mp.mpf(1)/x)
    h=mp.log(3)**2-li(3)+li(9)+li(-1)-li(-3)
    return combine(a,b,3*(4*h-3*d),3*(4*h-4*d+2*J),3*(2*d-4*J))
def direct(z):
    t,g=gauss(120,0,1)
    A,B=[g@r for r in factors(z,t)]
    x,g=gauss(24,0,1)
    out=0
    for p,P in zip(x,g):
        for q,Q in zip(x,g):
            w=1-(.25+.25*np.array([p,(1-p)*q,(1-p)*(1-q)]))
            out+=P*Q*(1-p)/16*g0(w,A,B)
    return out
def g0(w,A,B):
    # Direct sum over all spectator choices.
    out=0
    for k in range(3):
        y=(1-w[(k+1)%3])/w[k];Y=y*(1-y)
        out+=combine(A,B,2/Y-3,2*(1-Y)**2/Y,2-4*Y)/(w[k]**2*(1-w[k]))
    return out
if __name__=='__main__':
    mp.mp.dps=70
    doc=dict(cols=cols,observable='lim T*P(T); not the physical integrated pole',patch=[],tests=[])
    for z in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
        exact=analytic(z);y=direct(z)
        err=max(abs(y-exact.astype(float))/(1+abs(y)))
        print(z,exact.astype(float),err)
        assert err<1e-10
        doc['patch'].append(dict(z=z,analytic=[mp.nstr(v,35) for v in exact],quadrature=y.tolist(),scaled=float(err)))
    for z,v,w in [(.95,.5,[.55,.68,.77]),(.5,.31,[.6,.6,.8]),(.12,.72,[.83,.72,.45])]:
        a=tail(z,v,w);t=np.array([1e-3,1e-4,1e-5,1e-6,1e-7],dtype=np.longdouble)
        p=faces(z,v,t,w)*t[:,None]
        q=(10*p[1:]-p[:-1])/9
        err=np.max(abs(a-q[-1])/(1+abs(a)))
        print(z,a,err)
        assert err<1e-6
        doc['tests'].append(dict(z=z,v=v,w=w,limit=a.astype(float).tolist(),T=t.astype(float).tolist(),TP=p.astype(float).tolist(),scaled=float(err)))
    (root/'results/v13wall_tail.json').write_text(json.dumps(doc,indent=1)+'\n')
