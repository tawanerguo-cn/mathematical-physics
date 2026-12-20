"""Independent checks of the angular source and the four finite outer integrals."""
import numpy as np
from scipy.special import roots_legendre,roots_jacobi,spence
import mpmath as mp
from itertools import combinations
from v20edgeZ import root,polynomials,exact,outer,fan
import json

def algebra():
    from v20jetr import ring
    x,y,r,s,a,t,k=ring().gens()[:7]
    f,d=polynomials()
    L=x+y+r;S=L+s;K=(1+a)*(x+r)+s;Z=(1+a)*L+s
    H=(1+a)*r+s;R=r+s;U=x+R;V=x+r
    A0=x*y*H*Z;A1=x*y*R*K
    assert f['A']==A0+A1*t and f['G']==(x+y)*H+t*x*R
    assert f['E']*f['A']==f['G']*f['F']+f['B']**2
    assert f['B']==a*r*s*t*x*y and d['B']==s*x*(t+1)
    assert d['A'].derivative(5)*y*K==A1
    assert d['F'].derivative(5).derivative(5)*y*K==f['F'].derivative(5).derivative(5)
    assert (d['A'].subs({'v':0})*y*K-A0)*H*Z==A0*x*y*(1+a)**2
    # A positive length w gives a root t=-w. Verify d log(w)/d xi and
    # R'/(1-R), after clearing all denominators at xi=0.
    for key,c,e,g,h,j,l in [
        ('G',(x+y)*H,x*R,1,(x+y)*H,-Z-(1+a)*x,y*H*Z),
        ('F',Z,U,x,r*V*Z,-R*(H+(1+a)*V),a*r*V*H*Z),
        ('F',Z,K,s,V*K*Z,-R*((1+a)*x-s),a*r*V*H*Z)]:
        def at(m,n):
            return sum(int(v)*(-c)**i[5]*e**(n-i[5])*ring().term(1,tuple(0 if j==5 else k for j,k in enumerate(i)))
                for i,v in m.terms())
        assert at(f[key],2)==0
        assert at(d[key],2)*h==at(f[key].derivative(5),1)*g*c
        assert (g*H*K*Z-h*x*(1+a)**2)*c*A1*l==j*h*H*K*Z*(e*A0-c*A1)
    return True

def angular(b,x,y,r,s,a,t,n):
    # Independent graph Laplacian. Source for D12 and Schwinger parameter for D23.
    p=np.vstack([np.zeros(3),np.eye(3)])
    masses=np.array([x,y,r,s])
    kernel=np.zeros((3,3))
    for mask,k in [(15,1.),(7,a),(13,t)]:
        for i,j in combinations([i for i in range(4) if mask>>i&1],2):
            z=p[i]-p[j];kernel+=k*masses[i]*masses[j]*np.outer(z,z)
    e=p[1]-p[2];w=p[2]-p[3]
    # eta = sigma (1-v)/v. Each minor is affine in either source. Compute
    # both coefficients and xi derivatives by rank-one determinant identities.
    def minors(i):
        A=kernel[i:,i:];m=np.linalg.det(A);V=np.linalg.inv(A)
        u=e[i:];v=w[i:]
        g=u@V@u;h=v@V@v
        return m*np.array([1,h,g,g*h-(u@V@v)**2])
    E,F=minors(1),minors(0)
    q,wt=roots_jacobi(n,0,b-1);q=(1+q)/2;wt=wt*2**(-b)
    sigma=E[0]/E[1]
    def direct(M):
        a,c,d,e=M
        return a*q+c*sigma*(1-q),d*q+e*sigma*(1-q)
    H,J=direct(E);Q,W=direct(F)
    ref=sigma*np.dot(wt,H**(-3*b)*Q**(-1+2*b)*(3*b*J/H+(1-2*b)*W/Q))
    with mp.workdps(40):
        def raw(chi):
            A=(1+a)*x*y
            B=y*((1+a)*r+s)+chi
            C=s*((1+t)*x+y)
            G=(r+s)*((1+t)*x+y)+a*r*(x+y)+chi
            V=G*(A+B)-B*B
            U=G*(C+(1+t)*s*r)-C*C
            z=(B*C-s*y*G)**2/(U*V)
            return G**(-2*b)*U**(-b)*V**(-1+2*b)*mp.hyp2f1(1-2*b,b,1+b,z)/b
        val=-float(mp.diff(raw,0))
    return dict(b=b,x=[x,y,r,s],a=a,t=t,n=n,schwinger=float(ref),
                analytic=val,relative=abs(float(ref)/val-1))

def numeric(n,power):
    """Independent tensor rule on the simplex, with da/K^2 mapped to constant measure."""
    q,d=roots_legendre(n);q=(1+q)/2;d=d/2
    t=q**power/(q**power+(1-q)**power)
    d=d*power*t*(1-t)/(q*(1-q))
    w,v,z=t[None,None,:],t[:,None,None],t[None,:,None]
    wt=d[None,None,:]*d[:,None,None]*d[None,:,None]
    out=np.zeros(3)
    for m,weight in zip(t,d):
        x=m*w;r=m*(1-w);y=(1-m)*v;s=(1-m)*(1-v)
        U=m+s;R=r+s;L=m+y;a=(U/m)*z/(1-z)
        H=(1+a)*r+s;K=(1+a)*m+s;Z=(1+a)*L+s
        base=x*y*r*s*s/(L*R*m*U)*m*(1-m)*weight*wt
        lg=np.log(x*y**4*r*s*R**2*K**4/(U*H**2*Z**2))
        T=x*y*(1+a)**2/(H*Z)
        g=(x+y)*K/(x*Z);f=R*K/(U*H);j=R/H
        G=-(Z+(1+a)*x)*K/(H*Z)
        F=-y*R*K*(H+(1+a)*m)/(a*r*m*H*Z)
        J=-y*R*K*((1+a)*x-s)/(a*r*m*H*Z)
        p=3*(spence(g)-G*np.log1p(y*H/(x*Z)))+spence(f)-F*np.log1p(a*s*x/(U*H))+spence(j)-J*np.log(j)
        c=lg/2-1+T
        o=lg**2/4+lg*(T-1)+p
        out+=np.array([np.sum(base),np.sum(base*(c-.5)),np.sum(base*(o-c+(1+np.pi**2/4)/2))])
    return 8*out/np.array([2.,1.,1.])

def grids():
    values=np.array([float(c) for c in exact()])
    rows=[]
    for n,p in [(24,2.2),(32,2.2),(32,3.),(40,3.),(48,3.)]:
        a=numeric(n,p)
        rows.append(dict(n=n,p=p,values=a.tolist(),delta=(a-values).tolist()))
    return rows

def angle_cases():
    return [angular(*args,48)for args in [(.13,.42,.25,.07,.26,.51,1.3),
       (.21,.17,.08,.41,.34,3.7,5.),(.07,.4,.3,.11,.19,15.,18.),
       (.29,.21,.51,.12,.16,1.,0.),(.16,.05,.65,.2,.1,.04,3.8)]]
def alternate():
    from v20edgeZ_period import evaluate
    v,r=evaluate(order=(4,1,0,3),slow=True)
    assert tuple(v)==exact()
    return dict(gauge='r=1',order=['a','y','x','s'],ranks=r,exact=list(map(str,v)))
if __name__=='__main__':
    a=algebra();b=angle_cases();c=grids()
    print(a,b,c,flush=True)
    d=dict(algebra=a,angles=b,quadrature=c,alternate=alternate())
    (root/'results/v20edgeZ_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
