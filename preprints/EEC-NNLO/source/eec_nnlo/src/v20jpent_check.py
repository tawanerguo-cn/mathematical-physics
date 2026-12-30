"""Independent real-b checks at the integrand and angular level."""
from v20jpent_eik import *
import numpy as np
from scipy.special import hyp1f1,hyp2f1,gamma as gam,roots_jacobi,beta as Bfun,betainc
from scipy.integrate import quad_vec
def evalr(t,x):
    if isinstance(t,R):
        def h(p):return np.polynomial.polynomial.polyval(x,np.array(list(map(float,p.coeffs()))))
        return h(t.u)/h(t.v)
    return float(t)
def transformed(j,X,B):
    h=1+B;P=np.array(proj(j))
    def integrand(t):
        v=np.ones(1)
        for a,x in zip(P,X):
            v=np.kron(v,hyp1f1([h+a*B,B+a*B],h,-t*x))
        return v[:7]
    def at(y):
        t=y**(1/B)
        return integrand(t)
    left=quad_vec(at,0,1,epsabs=1e-12,epsrel=1e-12)[0]
    right=quad_vec(lambda x:integrand(1/x)*x**(-1-B),0,1,epsabs=1e-12,epsrel=1e-12)[0]
    return (left+B*right)/gam(h)
def angular_reference(j,g,ns,X,B):
    # Independent, unshifted Kummer product. Integer h varies with Gram^(-1).
    h=1+B-g
    al=B*np.array(proj(j))+np.array(ns)
    k=2*h+sum(al)
    if k<0.9:return None
    pref=gam(h)/gam(k)*np.prod(gam(h+al)/gam(h))*np.prod(X)**(-g)
    def y(q):return np.prod(hyp1f1(h+al,h,-q*X))
    a=quad_vec(lambda x:y(x**(1/h))/h,0,1,epsabs=1e-12,epsrel=1e-12)[0]
    d=quad_vec(lambda x:y(1/x)*x**(-1-h),0,1,epsabs=1e-12,epsrel=1e-12)[0]
    return pref*(a+d)*evalr(dimension(g),B)
def compare_kummer(X,B):
    out=[]
    X=np.array(X,float)
    P=[*X,*(1-X)]
    for j in [0,1,2]:
        v=transformed(j,X,B)
        S=float((np.array(connection(j)[0],float)[7,:7]@v))
        h=1+B
        sr=gam(h)**2*np.prod(X**(-(1+np.array(proj(j)))*B)/gam(1-B*np.array(proj(j))))
        out.append((j,'boundary',S,sr,abs(S-sr)))
        for g,n in [(0,(-1,0,0)),(0,(0,0,-1)),(0,(-1,1,-1)),(1,(0,0,1)),(1,(1,0,0)),(1,(2,0,-1)),(1,(-1,0,2))]:
            coef,G=angular(j,g,n)
            HH=np.prod(gam(1+B*(1+np.array(proj(j)))))/gam(1+B)
            a=HH*sum(np.prod(np.array(P)**w)*evalr(t,B)*v[i]for (w,i),t in coef.items())
            d=angular_reference(j,g,n,X,B)
            out.append((j,(g,n),a,d,abs(a-d)/(1+abs(d))))
    return out
if __name__=='__main__':
    for q0 in compare_kummer([.43,.31,.26],.127):print(*q0)

def regular_axis(X,B,V,*matrices):
    from scipy.linalg import solve_sylvester,expm
    A=B*matrices[0];I=np.eye(len(A))
    S=I.copy()
    Y=np.array([q*-B*L for q,L in matrices[1:]])
    c=np.array([q for q,L in matrices[1:]])
    weights=c[:,None,None]
    D=Y.copy()
    for n in range(1,130):
        R=solve_sylvester(n*I-A,A,sum(D))
        S+=R*X**n
        D=weights*D+Y@R
    return S@expm(A*np.log(X))@V
def check_kummer_initial(B):
    out=[];u=.28;t=.44
    for j in [0,1,2]:
        A,M,Z=proj(j)
        def gamprod(*a):return np.prod([gam(1+B*v)for v in a])
        R=gamprod(1,A)/gamprod(1+A)
        S=gamprod(1,1+A+Z)/gamprod(1+A,1+Z)
        C=gamprod(1,1)/gamprod(-A,-Z,-M)
        init=[]
        for i in range(7):
            if i<4:init.append(R);continue
            z=R*(1+A)/A-S/A*((1+Z)/(1+A+Z)if i&1 else 1)
            if i&1:z-=C/(1+A+Z)
            init.append(z)
        L=np.array([np.array(k[:7,:7],float)for k in connection(j)[1]])
        V=regular_axis(u,B,init,L[1],(1,L[2]))
        W=regular_axis(t,B,V,L[1]+L[2]+L[3],(1,L[0]),(u,L[4]),(1-u,L[5]))
        ref=transformed(j,np.array([1-t,t*u,t*(1-u)]),B)
        out.append((j,W.tolist(),ref.tolist(),np.max(abs(W-ref))))
    return out

def check_spin(B0=.009,u=.42,n=200):
    import v20jpent_zero as a
    out=[]
    x,wt=roots_jacobi(n,B0-.5,B0-.5);wt/=sum(wt)
    for det in (1,2):
        U,V=a.spin(det)
        vec=sum(B0**k*np.array(t,float).ravel()for k,t in enumerate(a.constants(det)))
        g=regular_axis(u,B0,vec,np.array(U,float),(1,np.array(V,float)))
        for i,j,h in [(2,2,1),(2,2,2),(2,2,3),(3,2,3),(2,3,1)]:
            P=a.plainmoment(det,i,j,h)
            exact=[sum(evalr(k,B0)*u**m[2]*(1-u)**m[3]*g[m0] for (m,m0),k in q.items())for q in P]
            z,w=roots_jacobi(n,4*B0+j,B0+i)
            z=(1+z)/2;w*=2**(-1-5*B0-i-j)
            W=z if det==2 else 1-z
            J=B0*(W/(1-W))**B0*betainc(B0,1-B0,1-W)*Bfun(B0,1-B0)
            Z=(u+z-2*u*z)[:,None]+(2*np.sqrt(u*(1-u)*z*(1-z)))[:,None]*x
            vals=(Z**(h-3*B0)@wt)*w
            ref=np.array([J@vals,vals.sum()])
            out.append((det,i,j,h,exact,ref.tolist(),np.max(abs(ref-exact))))
    return out

def syzygy():
    from v20jpent_boxinput import source,p,r,f,v,al
    M=s.Matrix([[0,0,p,1],[0,0,0,f],[p,0,0,0],[1,f,0,0]])
    Q0=s.Matrix([[1,1,1,1],[1,v,r,0]])
    G=(f*(1-v)-p*r-(1-f-p)*(v-r))**2-4*p*(1-f-p)*r*(v-r)
    for det,x in ((0,p),(1,r)):
        w,Y=source(det)
        A=s.Matrix(Y).jacobian(al)
        sig=(-1 if det==0 else 1)*G/2
        h=x*G.diff(x)/2-G-sig if det==0 else x*G.diff(x)/2-sig
        S=s.Matrix([[h,w],[0,sig]])
        for j in range(4):A[j,j]=s.expand((S*Q0)[0,j]-sum(A[:,j]))
        assert (A.T*M+M*A+x*G*M.diff(x)).applyfunc(s.expand).is_zero_matrix
        assert (Q0*A+x*G*Q0.diff(x)-S*Q0).applyfunc(s.expand).is_zero_matrix
        assert not s.expand(A.trace()+(G if det==0 else 0))
    return True
def check_eik(B0=.13,t=.51,u=.36):
    # Compare the canonical endpoint and the three convergent lambda integrals at positive b.
    v=np.array(eikmat(),float)
    Y=regular_axis(t,B0,[1.,0.,0.],v[1]+v[2]+v[3],(1,v[0]),(1-u,v[5]))
    ref=quad_vec(lambda x:(1-t*(1-x**(1/(2*B0))))**(-B0)*
       np.array([.5, -t*x**(1/(2*B0))/(2*(1-t*(1-x**(1/(2*B0))))),
        -t*(1-u)*x**(1/(2*B0))/(2*(1-t*(1-u)*(1-x**(1/(2*B0)))))]),0.,1.)[0]
    ref[0]=1
    return dict(canonical=Y.tolist(),raw=ref.tolist(),maximum=np.max(abs(Y-ref)))

def report():
    data=dict(IBP=syzygy(),J=check_spin(),kummer=compare_kummer([.43,.31,.26],.127),initial=check_kummer_initial(.127),eik=check_eik())
    for k in ['J','kummer','initial']:
        print(k,max(v[-1]for v in data[k]))
    print('eik',data['eik'])
    return data
if __name__=='__main__':
    (results/'v20jpent_check.json').write_text(json.dumps(report(),indent=1)+'\n',encoding='utf8')
