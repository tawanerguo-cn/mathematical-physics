"""Numerical checks of the angle map and all ordered-sector expansions."""
from v14wall_sector import compute,scaled
from v14wall import analytic,cols,json,root,np
from v13wall import walls
from v9dipole import projection,mp

def mapped(z,t,x,y):
    l=1-z*t
    J=t*(1-z)/l;K=1-t;H=z*t*K/l
    S=(1-x)*J+(1-y)*K+(1-x)*(1-y)*H
    v=x*(J+(1-y)*H)/(1-S)
    return np.array([v,1-(1-y)*K/S,1-(1-x)*J/S])
def local(z,t,x,y,reverse=False):
    v,k,l=mapped(z,t,x,y)
    w=np.array([k,l,2-k-l])
    h=1e-22
    num=abs(np.linalg.det(np.array([mapped(z,*([t,x,y]+d*1j*h)).imag/h for d in np.identity(3)])))
    L=1-z*t
    J=t*(1-z)/L;K=1-t;H=z*t*K/L
    r=1-x;s=1-y
    S=r*J+s*K+r*s*H
    A=J/(s*H);B=K/(r*H)
    jac=(1-z)/L**2*(1+1/A)/(1-S)*A*B/(r*s*(1+A+B)**3)
    # all matched ordered pairs with the same wall in the direct v13 formula
    raw=walls(z,v,w,1e-12,z,True)
    D=z*S/(1-z+z*S)
    closest=min(raw,key=lambda d:abs(d-D))
    assert abs(closest-D)<1e-11
    X=x*r;Y=y*s
    F=r*s*(J+s*H)*(K+r*H)/S
    u=1j*h
    def Q(a):return 2/a-3+u
    def G(a):return 2*(1-a)**2/a
    def P(a):return 2-4*a/(1+u)
    def N(a,b,c):return (2*a+b*b+c*c+u*(b+c)**2)/(b*c)
    def mix(g):return N(K,H,J)*g(X)*Q(Y)+N(J,H,K)*g(Y)*Q(X)
    pref=t*t*K*K/(2*L**3)*x*y*(H*J*K*(x*y*F)**2)**u/6
    a=pref*np.array([N(H,J,K)*Q(X)*Q(Y),mix(G),0,mix(P),0,0])
    if reverse:return a/jac
    # Reverse matching has the same T, v and exchanged w_k,w_l but different parents.
    aa=x*(J+s*H);bb=y*(K+r*H);cc=x*y*H
    xx=aa/(aa+S*l);yy=bb/(bb+S*k)
    tt=cc/(xx*yy)+(aa/l+S)*(1-k)
    a+=jac*local(z,tt,xx,yy,True)
    check=jac*raw[closest]
    return dict(input=[z,t,x,y],D=D,jac=jac,numeric=num,scaled=scaled(np.stack([a.real,a.imag/h]),check))
def produce():
    rows={}
    for z in (.01,.05,.1,.25,.5,.75,.9,.95,.99):
        a=analytic(z)
        n0=16+int(np.ceil(52/(-np.log(z))))
        larger=analytic(z,2*n0)
        b=compute(z,36);c=compute(z,50)
        with mp.workdps(40):
            T=float(projection(mp.mpf(str(z)),mp.mpf(0))((0,0,0)))
        rows[str(z)]=dict(series=a.tolist(),n=n0,change=scaled(a,larger),
            ordered36=b.tolist(),ordered50=c.tolist(),change_sector=scaled(b,c),
            vs_series=scaled(c[:,:3],a),lo_check=abs(a[:,0].sum()-2*T)/(1+2*T))
        print(z,rows[str(z)]['vs_series'],rows[str(z)]['change_sector'],flush=True)
    tests=[local(*p) for p in [(.55,.35,.43,.73),(.23,.58,.99991,.99994),(.95,.003,.82,.55),(.93,.71,.99,.36)]]
    print(tests)
    doc=dict(scope='Independent angular double-face J_D/u^2 on the whole Dalitz simplex and T strip. Not a physical RR sum.',variable='u=-epsilon',colors=cols,series_powers=[-4,-3,-2],ordered_powers=[-4,-3,-2,-1,0],points=rows,tests=tests)
    (root/'results/v14wall.json').write_text(json.dumps(doc,indent=1)+'\n')
if __name__=='__main__':produce()
