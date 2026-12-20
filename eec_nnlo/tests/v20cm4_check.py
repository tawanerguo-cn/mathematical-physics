"""Independent tests of the invariant C projector, normal weights and factorisation."""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_poles import *
from v20cm4_rule import rule
from v20virt_grid import Rlog
def spacetest(n=10,m=6):
    # Unit function, <s12^2>, unweighted C measure.
    out=np.zeros(3)
    for key in CHARTS:
        U,W=grid(key,n,m,[2.]*4)
        S,w,j=geom(key,U)
        out+=np.array([6*W@j,W@(j*(S*S).sum(1)),6*W@w])
    exact=np.array([1/12,1/240,119/12-np.pi**2])
    err=np.abs(out-exact)
    return dict(orders=[n,m],values=out.tolist(),errors=err.tolist())

def localtest():
    """Check each kind of edge independently with the full sparse quad kernel."""
    a,b,c=0,0,0
    rows=[]
    for key in ((0,-1,0),(0,0,1),(0,2,0),(0,1,1),(1,0,0),(1,2,1),(2,0,1),(2,2,0)):
        _,_,_,x,y,_=chart(key)
        for axis in (x,y):
            if axis is None:continue
            for eps in (1.e-3,1.e-7):
                U=[np.full(4,i)for i in [.42,.51,.63,.27]]+[(np.arange(4)+.5)/4]
                U[axis][:]=eps
                S,w,j=geom(key,U)
                q=kernel(True)(S)
                raw=(w[:,None]*q).mean(0)
                term=(soft_term if axis==x else col_term)
                d,A=term(key,U)
                l=np.log(eps)
                pred=A(l).mean(0)
                quad_err=max(abs(pred-raw)/(1+abs(pred)))
                if axis==y and eps==1.e-7:
                    from v20cm4_arb import ref
                    q=np.array([ref(s)[0]for s in S])
                    raw=(w[:,None]*q).mean(0)
                err=max(abs(pred-raw)/(1+abs(pred)))
                reg=max(abs(Rlog(S)-d-2*l))
                if eps==1.e-7:
                    a=max(a,err);b=max(b,reg)
                rows.append(dict(key=key,axis=axis,eps=eps,quad_error=float(quad_err),relerr=float(err),log_reg=float(reg)))
        if x is not None and y is not None:
            U=[np.full(4,i)for i in [.42,.51,.63,.27]]+[(np.arange(4)+.5)/4]
            U[x][:]=U[y][:]=1.e-8
            l=np.log(1.e-8)
            O=corner_term(key,U)[1](l,l)
            for fn in soft_term,col_term:
                c=max(c,np.max(abs(fn(key,U)[1](l)-O)/(1+abs(O))))
    return dict(rows=rows,deepest_relative=float(a),deepest_regulator=float(b),cross_projection=float(c))

def check_splitting(n):
    # Compare analytic time-like integrals with the x-dependent endpoint limits removed.
    Z2=Z
    z,w=quadrature(n)
    x=z**3/2;w=3*z*z*w
    y=1-x
    L,M=np.log(x),np.log1p(-x)
    m=list(map(float,json.loads((DEST/'v20virt_ct.json').read_text(encoding='utf8'))['soft_constants']))
    errors=[]
    for H,A,B in [(.3,.2,.5),(.9,.035,.065),(.08,.7,.22)]:
        Q=0.
        direct=0.
        predicted=0.
        for j,(h,a,b)in enumerate([(H,A,B),(A,B,H),(B,H,A)]):
            t,r,s=hard(h,a,b)
            def ends(F,N,f):
                V=N*(np.log(a)+np.log(b)) if j==0 else (2*F-N)*np.log(h)+N*np.log(a)
                C=N if j==0 else F
                U=F*(r+2*qv)+N*(s+2*gv+3*Z2)+f*2*pv
                def side(T):
                    p=t*(C*U+N*V*T/2)
                    q=-t*C*N*T
                    return np.stack([-q,p-q*T,2*p*T],axis=1)
                return side(L)/x[:,None]+side(M)/y[:,None]
            j=0
            Q=Q+colors(ends)
            j=1
            Q=Q+colors(ends)
            a,b=b,a
            Q=Q+colors(ends)
            a,b=b,a
            # Three distinct labellings are summed by col().
            predicted=predicted+dalitz(np.asarray(h),np.asarray(a),np.asarray(b),m)[2:]
            def softp(F,N,f):
                l,X,Y=np.log(h),np.log(a),np.log(b)
                m1,m2,m3,mv=m
                U=F*(r+2*qv)+N*(s+2*gv+3*Z2)+f*2*pv
                def piece(u,d,c):
                    return t*c*np.array([U-N*(u*u+m1)/2,U*u-N*(u**3/6+u*m1/2+m2/4),
                         U*(u*u/2+m1)+N*(-u**4/24+mv+(d*d-u*u)*m1/4-u*m2/4-m3/12)])
                return piece(l,X-Y,2*F-N)+piece(X,l-Y,N)+piece(Y,l-X,N)
            predicted=predicted-colors(softp)
        # dalitz() sums two quark parents and the gluon, whereas col() sums
        # three hard assignments with one fixed parent. Include all three parents.
        for h,a,b in [(H,A,B),(A,B,H),(B,H,A)]:
            p=col(h,a,b,x,0)
            q=col(h,a,b,x,1)-p
            mlog=(L+M)[:,None]
            direct=direct+np.stack([-q,p-q*mlog,2*p*mlog],axis=1)
        D=np.einsum('i,ijk->jk',w,direct-Q)
        errors.append(np.max(abs(D-predicted)/(1+abs(predicted)),axis=1).tolist())
    return errors

def main():
    d=dict(phase=[spacetest(n,m) for n,m in [(6,4),(10,6)]],
           local=localtest(),splitting={str(n):check_splitting(n) for n in [18,36,55]})
    errors={}
    for n,mode in [(4,'a'),(5,'a'),(5,'b')]:
        x,w=rule(n,mode)
        errors[f'{n}{mode}']=[float(abs(w@((-np.log(x))**j)-factorial(j)))for j in range(3)]
    d['quadrature']=errors
    print(d['phase'],d['splitting'])
    print({k:v for k,v in d['local'].items()if k!='rows'})
    assert max(d['phase'][-1]['errors'])<1.e-6
    assert d['local']['deepest_relative']<5.e-4 and d['local']['deepest_regulator']<2.e-5
    assert d['local']['cross_projection']<1.e-4
    assert np.max(d['splitting']['55'])<1.e-5
    assert max(max(q)for q in errors.values())<1.e-12
    save(DEST/'v20cm4_check.json',d)
if __name__=='__main__':main()

