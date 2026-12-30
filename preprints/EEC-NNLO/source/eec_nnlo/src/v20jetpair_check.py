"""Independent energy cubature and b-contour check using unshifted Gauss systems."""
import json
from math import prod
from itertools import permutations
from functools import lru_cache
from collections import defaultdict
from flint import arb,acb as C,acb_mat as Mat,ctx
from v20input import colors,results
from v20jetpair import split,read
from v20rv_fuchs import gauss,B,Sys,eye

def kron(A,B):
    return Mat([[x*y for x in row for y in other]for row in A.tolist() for other in B.tolist()])
def tensor(A,B):
    P=eye(A.A.nrows());Q=eye(B.A.nrows())
    return Sys(kron(A.A,Q)+kron(P,B.A),kron(A.B,Q)+kron(P,B.B),kron(A.v,B.v))

def numeric(b,N):
    def f(pair):return pair[0]+b*pair[1]
    @lru_cache(None)
    def scalar(F,a,d,g):
        val=prod(B(f(x),f(y))for x,y in F)
        if not g:return val
        H=None
        for x,y in g:
            p=f(x);q=f(y)
            val*=B(p,q)
            X=gauss(1,p,p+q)
            H=X if H is None else tensor(H,X)
        return val*H.beta(f(a),f(d),N)
    return lambda J,X:scalar(*split(J,X))

def bubble(a,c,h):
    return (h-a).gamma()*(h-c).gamma()*(a+c-h).gamma()/(a.gamma()*c.gamma()*(2*h-a-c).gamma())

def val(tab,b,N):
    h=1+b;one=C(1)
    E=numeric(b,N)
    U=bubble(one,one,h)
    ang={3:U*bubble(one,2-h,h),4:U**2}
    norm=8*(-3*arb.const_euler()*b).exp()/(h*h.gamma())
    res=defaultdict(lambda:C(0))
    for (J,k,X,c),v in tab.items():
        coeff=sum(y*b**i for i,y in enumerate(v.coeffs()))
        q=norm*ang[k]*E(J,X)*coeff
        res[J,k,colors[c]]+=q
        res[(),0,colors[c]]+=q
    return res

def circle(tab,n,r,N):
    co=defaultdict(lambda:[C(0)]*7)
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp()
        factor=1 if j in (0,n//2) else 2
        for key,y in val(tab,b,N).items():
            for i in range(7):co[key][i]+=factor*(y*b**(5-i)).real.mid()/n
    return co

def sector(E,b,n):
    # Independent order-sector integration of all original energy masks.
    import numpy as np
    from scipy.special import roots_jacobi
    @lru_cache(None)
    def rule(i,a):
        u,w=roots_jacobi(n,0,a-1)
        shp=[1,1,1];shp[i]=n
        return ((1+u)/2).reshape(shp),(w*2**(-a)).reshape(shp)
    vals={}
    for J,X in E:
        lam=[x+2*b for x in X]
        total=0.
        for perm in permutations(range(4)):
            ids=[sorted(perm.index(i)for i in range(4)if m>>i&1)for m in J]
            exp=[sum(lam[perm[i]]for i in range(k,4))-sum(p[0]>=k for p in ids)for k in (1,2,3)]
            assert min(exp)>0
            R,W=zip(*(rule(i,e)for i,e in enumerate(exp)))
            a,d,g=R
            factor=(1+a*(1+d*(1+g)))**(len(J)-sum(lam))
            for p in ids:
                factor/=sum(prod(R[p[0]:i]) for i in p)
            total+=np.sum(factor*prod(W))
        vals[J,X]=float(total)
    return vals

def angular_check():
    # At shifted propagator power a, both numerator integrals have a convergence
    # region 1 < 3*a-2*h, 1 < 2*a-h, a < h. Then continue the scale Gamma.
    from scipy.special import beta, gamma,roots_jacobi
    import numpy as np
    rows=[]
    for a,h in [(1.42,1.57),(1.,1.173)]:
        d=h-a
        def beta_rule(p,q):
            v,w=roots_jacobi(12,q-1,p-1)
            return (v+1)/2,w*2**(1-p-q)
        def F(i,j):
            return gamma(h-i)*gamma(h-j)*gamma(i+j-h)/(gamma(i)*gamma(j)*gamma(2*h-i-j))
        r,v=beta_rule(d,2*d);w,W=beta_rule(d,d)
        # Chain, Schwinger inverse times. Integrate the unused simplex coordinate.
        lam=3*a-2*h
        norm=gamma(lam)*sum(W)/gamma(a)**3
        P=(1-r)**2+h*r*(1-r)/(lam-1)
        y=np.array([norm*sum(v),norm*sum(v*P)])
        z=np.array([F(a,a)*F(a,2*a-h),F(a,a)*F(a,2*a-h-1)])
        # Two separate Gaussian integrals. Include the distance-squared insertion.
        g=2*a-h
        b=gamma(g)*sum(W)/gamma(a)**2
        q=sum(W*(w**2+h*w*(1-w)/(g-1)))/sum(W)
        y=np.r_[y,b*b,b*b*(2*q-.5)]
        z=np.r_[z,F(a,a)**2,F(a,a)*(2*F(a-1,a)-F(a,a)/2)]
        check=dict(a=a,h=h,ordinary=a!=1,schwinger=y.tolist(),bubble=z.tolist(),max_rel=float(max(abs(y/z-1))))
        rows.append(check)
        assert check['max_rel']<1e-11
    return rows

def run():
    ctx.prec=230
    tab,recs,graphs=read()
    obj=json.loads((results/'v20jetpair.json').read_text(encoding='utf8'))
    import sympy as s
    expected={(tuple(J),k,c):[C(str(s.sympify(i).evalf(55)))for i in a]for J,k,c,a in obj['terms']}
    expected.update({((),0,c):[C(i)for i in L]for c,L in obj['numeric'].items()})
    tests=[]
    for n,r,N in [(20,'.019',98),(32,'.012',145)]:
        a=circle(tab,n,r,N)
        err=max(float(abs(x-y)/(1+abs(y)))for key,L in expected.items()for x,y in zip(a[key],L))
        print(n,r,N,err,flush=True)
        tests.append(dict(n=n,r=r,N=N,scaled=err,values={c:[i.real.mid().str(35,radius=False)for i in a[(),0,c]]for c in obj['values']}))
    b=C('.173')
    E=numeric(b,150)
    refs={(J,X):float(E(J,X).real)for J,k,X,c in tab}
    rows=[dict(J=J,X=X,gauss=y)for (J,X),y in sorted(refs.items())]
    for n in (8,13,20):
        vals=sector(refs,.173,n)
        for row in rows:
            key=row['J'],row['X']
            row[f'sector_{n}']=vals[key]
            row[f'rel_{n}']=abs(vals[key]/refs[key]-1)
        print(n,max(x[f'rel_{n}']for x in rows),flush=True)
    out=dict(b='.173',energies=rows,circles=tests,angles=angular_check())
    (results/'v20jetpair_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
