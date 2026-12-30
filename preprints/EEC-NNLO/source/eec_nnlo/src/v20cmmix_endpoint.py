"""Integrated endpoint sectors left after removing the C4 and AP faces."""
from v20cmmix_counter import *
def exp3(f,n):
    res=np.zeros(5,np.longdouble)
    for H,A,B,wt in simplex(n):
        t=np.log(f(H,A,B))
        for j in range(5):
            res[j]+=wt.sum();wt=wt*t/(j+1)
    return res.astype(float)
def fc(t):
    g=mp.exp(2*mp.euler*t)*mp.gamma(1+2*t)
    return [4/g**2,t*(mp.beta(2*t,1-2*t)-mp.beta(1+2*t,1-2*t)+mp.beta(2+2*t,1-2*t)/2)]
def endpoint(n=44):
    import sympy as sp
    A=exp3(lambda H,A,B:A*B*(A+H)**2*(B+H)**2/H**3,n)
    B=exp3(lambda H,A,B:A*B*(B+H)**2/H,n)
    gg,q=cauchy(fc)
    M=disk();T=mul(DO()[0],gg)-M
    V=2*tri()-mul(M,q)
    K=T[2]*(5/8-np.pi**2/6)+float(sp.sympify(read('v20cmmix_s2')['sum']))
    U=V.copy();U[-1]+=2*K
    assert np.allclose([*U[:2],*T[:2],T[2]-2*U[2]],0,atol=1e-12,rtol=0)
    R=mul(B,U)-mul(A,T)/4
    return dict(n=n,A=A.tolist(),B=B.tolist(),M=M.tolist(),T=T.tolist(),V=V.tolist(),K=K,U=U.tolist(),R=R.tolist())

def check(n=100):
    g,w=roots_legendre(n)
    v=((1+g.astype(np.longdouble))/2)**5/2;w=5*v/(1+g)*w
    E=np.r_[v,1-v]; L=np.r_[1-v,v];W=np.r_[w,w]
    x=E[:,None];y=L[:,None];t=E[None,:];q=L[None,:]
    R=x+y*t
    ln=np.log1p(y*t/x);lr=np.log(x)+ln
    D=(3*t**2*x**3-6*t**2*x**2+3*t**2*x-4*t*x**3+4*t*x**2+11*t*x-11*t+x**3+2*x**2-13*x)
    Q=(1+x*x)/2
    soft=(-11/3-4*np.log(t)+2*np.log(q))/t
    g,h=-D/(6*R**2),(1+x*x)/R*np.log(t)
    v=(W[:,None]*W[None,:]*np.array([g*lr,h*lr,Q/y*soft*ln,g+h])).sum((1,2))
    return v.astype(float)
if __name__=='__main__':
    ans=endpoint()
    independent=check()
    T,V=map(np.array,[ans['T'],ans['V']])
    import sympy as sp
    target=np.array([float(sp.sympify(e))for e in read('v20cmmix_s2')['zt']]+[V[3]-T[3]/2+.75*T[2]])
    assert np.max(abs(independent-target))<4e-10
    ans.update(quadrature=independent.tolist(),target=target.tolist(),
            lower_n=endpoint(30)['R'],net=(np.array(read('v20cmmix_counter_18_15_32')['match'])+ans['R']).tolist())
    print(ans)
    save('v20cmmix_endpoint',ans)
