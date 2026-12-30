"""Independent angular and projected-connection tests for the two q-residue triangles."""
from v20rvjet_piweight import *
from v20rvjet_FAf_test import evaluate
from mpmath import mp
def check_direct():
    with mp.workdps(50):
        b=mp.mpf('0.75')
        u=mp.mpf('0.16');w=mp.mpf('0.51')
        m=u+w-2*u*w;D=4*u*(1-u)*w*(1-w)
        R={h:mp.gauss_quadrature(106,'jacobi',b+h-mp.mpf('.5'),b+h-mp.mpf('.5')) for h in (0,-1)}
        for j in (0,1):
            v=b*(1-3*j)
            @lru_cache(None)
            def fun(t):
                z=m+mp.sqrt(D)*t
                return z,mp.hyp2f1(1,v,1+v,1-z)
            def term(a,c,h,kind):
                def integr(t):
                    z,H=fun(t)
                    return z**a*(1-z)**(c-3*j*b)*[1,H-1,H][kind]
                return D**h*mp.fsum(v0*integr(t)for t,v0 in zip(*R[h]))/mp.beta(mp.mpf('.5'),b+mp.mpf('.5'))
            V=[]
            for i in sel(j):
                k=i//2
                V.append([1,u-w,1-u-w][k]*term(-int(k==1),-int(k==2),0,i%2))
            for n in (0,1):
                got=mp.fsum(evaluate(r,b)*u**a*(1-u)**d*w**h*(1-w)**k*(u-w)**p*(1-u-w)**q*V[i]
                    for (a,d,h,k,p,q,i),r in gram_p(j,n).items())
                ref=term(0,n,-1,2)
                assert abs(got-ref)<mp.mpf('1e-18'),(j,n,got-ref)
def test_flatness():
    check_direct()
    for i in (0,2):
        for j in (0,1):
            M,X,C=wmat(i,j)
            L=sum((A*v for A,v in zip(M,X)),s.zeros(M[0].rows,X[0].cols))
            W=s.Matrix.hstack(*L.nullspace())
            assert all((L*t*W).is_zero_matrix for t in C)
            for t,u in ((s.Rational(1,5),s.Rational(2,3)),(s.Rational(3,7),s.Rational(2,7))):
                rho=1-t*u;D=t+u-2*t*u
                A=C[0]/t+C[1]/(t-1)-C[4]*u/rho+C[5]*(1-2*u)/D
                B=C[2]/u+C[3]/(u-1)-C[4]*t/rho+C[5]*(1-2*t)/D
                assert ((A*B-B*A)*W).is_zero_matrix,(i,j)
            print('flat connection on the angular space',i,j)
if __name__=='__main__':test_flatness()

