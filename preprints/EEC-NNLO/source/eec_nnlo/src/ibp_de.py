"""Parameterized cut IBP for d-dimensional 3-parton and 4-parton PP sectors.
Run from project root with python src/ibp_de.py. No external IBP solver."""
from __future__ import annotations
from pathlib import Path
import json, time, functools
import mpmath as mp
import sympy as s

OUT=Path(__file__).resolve().parents[1]/'results'
z,e,v,t,u=s.symbols('z eps nu t u')
a=1-z
N=4-2*e
B=N-v


def ff_rank(M,subs,p=1000000007):
    """Independent evaluation over a prime field."""
    A=[]
    for row in M.tolist():
        row0=[]
        for elem in row:
            num,den=s.fraction(s.cancel(elem.subs(subs)))
            row0.append(int(num)*pow(int(den),-1,p)%p)
        A.append(row0)
    piv=0
    for j in range(M.cols):
        j0=next((k for k in range(piv,M.rows) if A[k][j]),None)
        if j0 is None:
            continue
        A[piv],A[j0]=A[j0],A[piv]
        inv=pow(A[piv][j],-1,p)
        for i in range(piv+1,M.rows):
            coef=inv*A[i][j]%p
            A[i]=[(x-coef*y)%p for x,y in zip(A[i],A[piv])]
        piv+=1
    return piv


def three():
    """Generate 3-body polynomials and solve a restricted cut-IBP family."""
    x=(1-u)/z
    y=(1-x)/u
    def terms(U,V,W):
        kernel=(1-e)*(U/V+V/U)+2*W/(U*V)-2*e
        expr=s.cancel(x**2*y**2/(2*u)*kernel)
        num,den=s.fraction(expr)
        den=s.Poly(den,u)
        assert len(den.terms())==1
        (m,),d=den.terms()[0]
        return {j-m:s.factor(c/d) for (j,),c in s.Poly(num,u).terms()}
    integrands=[terms(1-y,1-x,z*x*y),terms(z*x*y,1-x,1-y)]
    lo=min(-2,*[min(k) for k in integrands])
    hi=max(1,*[max(k) for k in integrands])
    inds=[i for i in range(lo,hi+1) if i not in (0,-1)]+[0,-1]
    def ibp(n):
        return {n+1:-(n+2-2*e),n:(n+1)*(1+a),n-1:-(n+2*e)*a}
    mat=s.Matrix([[ibp(n).get(i,0) for i in inds] for n in range(lo+1,hi)])
    red=(-mat[:,:-2].inv()*mat[:,-2:]).applyfunc(s.factor).col_join(s.eye(2))
    assert (mat*red).applyfunc(s.cancel).is_zero_matrix
    vec=s.Matrix([[k.get(i,0) for i in inds] for k in integrands])
    coeff=(vec*red).applyfunc(s.factor)
    M=s.Matrix([((n+2*e)/z*(red[inds.index(n),:]-red[inds.index(n-1),:])).applyfunc(s.factor)
                for n in (0,-1)])
    # M is stacked rows, sympy versions can return a single column for nested matrices.
    M=M.reshape(2,2)
    return {'indices':inds,'ibp':mat,'reduce':red,'pair_coeff':coeff,'M':M,
            'basis':['T_0','T_-1'],'pair_rows':['q qbar','one of two qg'],
            'common':'exp(EulerGamma*eps)/gamma(1-eps) / (z*(1-z))**eps',
            'initial_z0':'T_0=T_-1=beta(1-2*eps,1-2*eps)'}


def four():
    """Generate r/s IBP with both scale-difference and tangent-field generators."""
    A,M,L,X,J,H,K=s.symbols('A M L X J H K')
    keys={(-2,-1):A,(-2,0):M,(0,1):L,(-1,1):X,(-1,-1):J,(-1,0):H,(0,0):K}
    def I(i,j):
        return keys[tuple(sorted((i,j)))]
    def E(i,j):
        return I(i-1,j-1)-I(i-1,j)-I(i,j-1)+I(i,j)
    def scale(i,j):
        return (j-i)*I(i,j)+(B+i)*I(i+1,j)-(B+j)*I(i,j+1)
    def tangent(i,j):
        return (N-B-i)*I(i,j)+(B+i)*I(i+1,j)-a*((-i*E(i,j) if i else 0)+(B+i)*E(i+1,j))
    eqs=[scale(-2,-1),tangent(-1,0),scale(-1,0),tangent(0,0)]
    ints=[A,M,L,X,J,H,K]
    mat=s.linear_eq_to_matrix(eqs,ints)[0]
    red=(-mat[:,:-3].inv()*mat[:,-3:]).applyfunc(s.factor).col_join(s.eye(3))
    assert (mat*red).applyfunc(s.cancel).is_zero_matrix
    def Dz(i,j):
        return (N-B-i)*I(i,j)/a+(B+i)*I(i+1,j)/a
    D=s.linear_eq_to_matrix([Dz(-1,-1),Dz(-1,0),Dz(0,0)],ints)[0]
    de=(D*red).applyfunc(s.factor)
    raw=(1-e)*a*M+(z-e*a)*J+z*(K-a*E(0,0))
    coeff=(s.linear_eq_to_matrix([raw],ints)[0]*red).applyfunc(s.factor)
    return {'indices':[str(q) for q in ints],'index_shifts':{str(k):list(pair) for pair,k in keys.items()},
            'ibp':mat,'reduce':red,'pair_coeff':coeff,'M':de,'basis':['J','H','K'],
            'common':'exp(EulerGamma*eps)/gamma(1-eps) / (z*(1-z))**eps',
            'initial_z0':'see derivations/ibp_pp.md, J/H/K multiplied by -nu for pole stripping'}


@functools.lru_cache(None)
def functions(problem):
    d=three() if problem==3 else four()
    coeff=s.lambdify((z,e,v),d['pair_coeff'],modules='mpmath')
    # Equations are M0/z + M1/(1-z).
    M=d['M']
    M0=(z*M).applyfunc(lambda q:s.cancel(q).subs(z,0))
    M1=((1-z)*M).applyfunc(lambda q:s.cancel(q).subs(z,1))
    assert (M-M0/z-M1/(1-z)).applyfunc(s.cancel).is_zero_matrix
    return tuple([coeff]+[s.lambdify((e,v),q,modules='mpmath') for q in (M0,M1)])


def integrate(problem,z,eps=0,nu=0):
    """Evaluate the normalized DE by exact Taylor recursion; 4-body returns -nu G."""
    eps,nu,z=map(mp.mpf,(eps,nu,z))
    if not 0<z<1:
        raise ValueError('0 < z < 1 required')
    if not (-mp.mpf('0.4')<eps<mp.mpf('0.4') and -1<nu<1):
        raise ValueError('Use |eps|<0.4 and |nu|<1 for this boundary implementation')
    coeff,m0,m1=functions(problem)
    M0=m0(eps,nu)
    M1=m1(eps,nu)
    if problem==3:
        x=mp.beta(1-2*eps,1-2*eps)
        init=mp.matrix([x,x])
    else:
        n=4-2*eps
        l=n-nu-1
        norm=mp.gamma(n)*mp.gamma(1-nu)/mp.gamma(n-nu)
        h=mp.beta(l,n)
        k=mp.beta(l+1,n)
        if not nu:
            j=2*h
        else:
            j=h*mp.hyper([1,l,n],[l+1,l+n],1)
        init=norm*mp.matrix([j,h,k])
    assert mp.norm(M0*init)<mp.eps*1000
    partial=init.copy()
    result=init.copy()
    zn=mp.mpf(1)
    for k in range(1,100000):
        term=mp.lu_solve(k*mp.eye(len(init))-M0,M1*partial)
        partial+=term
        zn*=z
        result+=zn*term
        if mp.norm(term)*zn<mp.eps*(1-z)*mp.norm(result):
            break
    else:
        raise ValueError('Use transformed series near the back-to-back point')
    common=mp.exp(mp.euler*eps)/mp.gamma(1-eps)/(z*(1-z))**eps
    return tuple(coeff(z,eps,nu)*result*common)


def direct_three(z,eps):
    """3-body raw amplitude including dimensionally regularized antenna and phase space."""
    z,eps=mp.mpf(z),mp.mpf(eps)
    def f(x,qg):
        den=1-z*x
        y=(1-x)/den
        uv=x*(1-z)/den
        uu=z*x*y
        U,V,W=(uu,1-x,uv) if qg else (uv,1-x,uu)
        return ((1-eps)*(U/V+V/U)+2*W/(U*V)-2*eps)*(U*V*W)**(-eps)*(x*y)**2/(2*den)
    norm=mp.exp(mp.euler*eps)/mp.gamma(1-eps)
    return tuple(norm*mp.quad(lambda x:f(x,qg),[0,1]) for qg in (False,True))


def direct_four(z,eps,nu):
    """Independent y integration via Euler beta. Require nu<0 for absolute convergence."""
    z,eps,nu=mp.mpf(z),mp.mpf(eps),mp.mpf(nu)
    if nu>=0:
        raise ValueError('use nu<0')
    n=4-2*eps
    a=1-z
    def f(x):
        d=1-z*x
        y=(1-x)/d
        # For y close to 1, Pfaff continuation is handled by mpmath.
        q=(1-eps)*a/(1-x)**2
        b=(z-eps*a)/(1-x)
        p=mp.hyp2f1(1,n,n-nu,y)
        r=mp.hyp2f1(1,n,n+1-nu,y)
        return x**(n-1)*y**n*(1-x)**(-1-nu)*(q+b*p-z*nu*r/(n-nu))
    norm=mp.exp(mp.euler*eps)/mp.gamma(1-eps)/(z*a)**eps
    return norm*(-nu)*mp.beta(n,-nu)*mp.quad(f,[0,mp.mpf('0.5'),1])


def pole_audit():
    """Show cancellation before setting eps=0; q_ij multiplies nu^i eps^j."""
    q00,q10,q01,q20,q11,q02,b,r1,r2=s.symbols('q00 q10 q01 q20 q11 q02 b r1 r2')
    def Q(x):return q00+e*q01+x*q10+e**2*q02+e*x*q11+x**2*q20
    rho=b*(1+r1*e+r2*e**2)
    K=rho*(1-s.pi**2*e**2/3)
    T=b**2*Q(0)/e**2
    R=-2*b*rho*Q(e)/e**2
    V=rho*K*Q(2*e)/e**2
    result={name:{str(p):str(s.factor(obj.expand().coeff(e,p))) for p in range(-4,1)}
                for name,obj in [('VV_CT',T),('RV_CT',R),('RV_bubble',V),('sum',T+R+V)]}
    assert all(result['sum'][str(i)]=='0' for i in range(-4,0))
    return result


def main():
    start=time.time()
    mp.mp.dps=36
    out={}
    for nb,f in [(3,three),(4,four)]:
        item=f()
        mat=item['ibp']
        item['finite_field_rank']=[]
        for p,t0,t1,t2 in [(1000000007,2,3,5),(1000000009,11,7,13),(998244353,17,19,23)]:
            point={z:t0,e:t1,v:t2}
            rank=ff_rank(mat,point,p)
            assert rank==mat.rows
            item['finite_field_rank'].append(dict(p=p,z=t0,eps=t1,nu=t2,rank=rank))
        out[str(nb)]={k:([list(map(str,row)) for row in val.tolist()] if isinstance(val,s.MatrixBase) else val)
                      for k,val in item.items()}
    out['pole_audit']=pole_audit()
    checks=[]
    for z0,eps,nu in [('.11','-.12','-.37'),('.5','.04','-.22'),('.88','-.09','-.25')]:
        d3=direct_three(z0,eps)
        d4=direct_four(z0,eps,nu)
        de3=integrate(3,z0,eps)
        de4=integrate(4,z0,eps,nu)[0]
        massless=integrate(4,z0,eps,0)[0]
        check=dict(z=z0,eps=eps,nu=nu)
        for name,u,w in [('pp3',d3[0],de3[0]),('qg3',d3[1],de3[1]),('pp4',d4,de4),('matching',d3[0],massless)]:
            check[name]={'direct':str(u),'de':str(w),'abs_error':str(abs(u-w))}
            assert abs(u-w)<mp.mpf('1e-29')*(1+abs(u)),(name,check)
        print(check,flush=True)
        checks.append(check)
    out['checks']=checks
    out['dps']=mp.mp.dps
    (OUT/'ibp_de.json').write_text(json.dumps(out,indent=2)+'\n')
    print('elapsed seconds',time.time()-start)


if __name__=='__main__':
    main()
