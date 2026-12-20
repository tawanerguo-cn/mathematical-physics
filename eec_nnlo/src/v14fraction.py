"""Analytic finite part of the mixed overlap after the u integral.
Fraction subtraction is done in d=4 on the integrated homogeneous layer only."""
from v14strip import *
from mpmath import mp
from functools import lru_cache
def marked(a,gluon,F,N,f):
    # p0/r + p1/(1-r) + polynomial
    if gluon:
        p0=p1=N
        P=[f-2*N,N-2*f,2*f-N]
    else:
        p0=N;p1=2*F-N
        P=[-F-N/2,N-F]
    l=mp.log(a)
    coeff=[a*(p0-p1/(1+a))]+[a*k for k in P]
    value=-p1*a/(1+a)*mp.zeta(2)
    for j in range(len(P),0,-1):
        t=coeff[j]/a
        value+=t*(l-1/mp.mpf(j))/j
        coeff[j-1]-=t
    return value+coeff[0]*(l*mp.log1p(a)+mp.polylog(2,-a))/a
@lru_cache(None)
def exact(F,N,f):
    H,A=geom()[2:]
    M=lambda v:mp.mpf(str(v))
    lm=mp.log(M(min(A)))
    out=mp.matrix(3,1);ep=mp.matrix(3,1)
    for g in range(3):
        Q=N if not g else F
        D=-F*mp.mpf(3)/2 if g else -N*mp.mpf(11)/6+f*mp.mpf(2)/3
        a,b=[i for i in range(3) if i!=g]
        T=M((2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g]))
        for i,j in ds:
            E=T/3*(N if g in (i,j) else 2*F-N)*M(H[i,j]/(A[i]*A[j]))
            l=mp.log(M(H[i,j]))
            if i==0:
                a=M(A[0]/A[j])
                e=mp.log(M(A[0]))-l
                v=D*e-marked(a,g==0,F,N,f)
                boundary=Q*e-(N if not g else 2*F-N)/2*a*mp.log(a)/(1+a)
            else:
                e=M(A[j]/(A[i]+A[j]))*mp.log(M(A[i]))+M(A[i]/(A[i]+A[j]))*mp.log(M(A[j]))-l
                v=D*e;boundary=Q*e
            extra=mp.matrix([0,0,0])
            for k in (1,2,3):
                W=N*(i==0) if k==3 else (N if g in (0,k) else 2*F-N)-N*((0,k)==(i,j))
                extra+=W*mp.matrix([lm+mp.log(M(A[0] if k==3 else H[0,k])),int(k==3),0])/2
            ep+=E*(mp.matrix([boundary,0,0])-extra)
            out+=E*mp.matrix([v-Q*(lm**2+mp.zeta(2)),D-2*Q*lm,-Q])
    return np.array([[R(str(t)) for t in y] for y in [out,ep]])
def run(n):
    mp.dps=45
    a=np.array([exact(*v) for v in samples])
    val=iv@a[:,0,:];end=iv@a[:,1,:]
    U,W=roots_legendre(n)
    direct=np.zeros((5,3),R)
    for t,w in zip(U,W):
        y=R((1+t)/2);x=y*y/2
        diff=iv@np.array([coefficients(x,*v)for v in samples])-end/(x*(1-x))
        direct+=w*y*diff
    err=float(np.max(abs(direct-val)/(1+abs(val))))
    print(n,err,flush=True)
    return dict(n=n,closed=val.astype(float).tolist(),endpoint=end.astype(float).tolist(),quad=direct.astype(float).tolist(),error=err)
if __name__=='__main__':
    (root/'results/v14fraction.json').write_text(json.dumps(dict(scope='4d symmetric finite part after integration of the u model at fixed wide angles. No matching to CDR soft terms implied.',colors=cols,rows=[run(n)for n in (60,120,240)]),indent=1)+'\n')
