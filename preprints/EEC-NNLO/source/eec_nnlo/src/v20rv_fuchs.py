"""Euler averages of Fuchsian systems on the interval with meromorphic parameters."""
from flint import acb as C, acb_mat as Mat, ctx
from functools import lru_cache
from dataclasses import dataclass
half=C(1)/2
def B(a,b):
    return a.gamma()*b.gamma()*(a+b).rgamma()
@lru_cache(None)
def eye(r):
    return Mat([[int(i==j) for j in range(r)] for i in range(r)])
def blocks(a,b,c,d):
    return Mat([x+y for x,y in zip(a.tolist()+c.tolist(),b.tolist()+d.tolist())])
def stack(a,b):
    return Mat(a.tolist()+b.tolist())

@dataclass
class Sys:
    """y'=(A/x+B/(x-1))y. The column v gives y(1/2)."""
    A: Mat
    B: Mat
    v: Mat
    def flip(self):
        return Sys(self.B,self.A,self.v)
    def wt(self,a=0,b=0):
        I=eye(self.A.nrows())
        return Sys(self.A+I*a,self.B+I*b,self.v*half**(a+b))

    def euler(self,a,b,N,negative=False,solver=None):
        """Integrate with t^(a-1) (1-t)^(b-1) dt, argument x*t."""
        a,b=C(a),C(b)
        A=self.A
        I=eye(A.nrows())
        D=self.B-I
        # J_n at x=1/2, shifted B -> B-I. Use a Taylor series about t=1.
        X=(-2*A-D) if negative else D-A
        Y=(A+D) if negative else -A-D
        v=self.v/2 if negative else self.v*2
        last=0*v
        u=B(a+N,b)
        j0=v*u
        j1=v*(u*(a+N)/(a+N+b))
        for i in range(1,N):
            w=((X*v+v*(3*(i-1))+Y*last-last*(i-2))/(2*i) if negative else
               (X*v+Y*last+last*(i-2))/i)
            last,v=v,w.mid()
            u=u*(b+i-1)/(a+N+b+i-1)
            j0+=v*u
            j1+=v*(u*(a+N)/(a+N+b+i))
        # Backward recurrence toward n=0
        M=A+I*a
        L=I*(b-1)-D if negative else 3*M+I*(2*b+1)+D
        R=M+D+I*(b+1)
        for n in range(N-1,-1,-1):
            if negative:
                rhs=L*j0+R*j1+j1*n
                j0,j1=(M+I*n).solve(rhs).mid(),j0
            else:
                rhs=L*j0-R*j1+(3*j0-j1)*n
                v=solver(a+n,rhs) if solver else (M+I*n).solve(rhs)
                j0,j1=(v/2).mid(),j0
        zero=0*I
        # state Y=T y, W=T(x*t/(x*t-1)*y)
        aa=blocks(A,self.B,zero,I*(1-a-b))
        bb=blocks(zero,zero,M,self.B+I*(b-1))
        return Sys(aa,bb,stack(j0+j1,j1) if negative else stack(j0-j1/2,-j1/2))

    def step(self,x,dx,v,N):
        """Taylor at x to x+dx, |dx| < min(x,1-x)."""
        x=C(x); dx=C(dx)
        R=dx/(x*(x-1))
        A=(self.A*(x-1)+self.B*x)*R
        B=(self.A+self.B)*(R*dx)
        U=(1-2*x)*R
        W=-dx*R
        last=v*0
        y=v
        for j in range(N-1):
            t=(A*v+B*last+v*(U*j)+last*(W*(j-1)))/(j+1)
            last,v=v,t.mid()
            y+=v
        return y.mid()

    def values(self,angles,N,vector=False):
        # Distinct angle strings strictly between 0 and 1.
        ans={s:self.v if vector else self.v[0,0] for s in angles if float(s)==.5}
        for sign in [-1,1]:
            x=half; v=self.v; d=.5
            for s in sorted((s for s in angles if (float(s)-.5)*sign>0),key=lambda s:sign*float(s)):
                t=C(s)
                while abs(float(s)-float(x.real)) > .5000001*d:
                    step=sign*(x if sign<0 else 1-x)/2
                    v=self.step(x,step,v,N)
                    x+=step;d/=2
                v=self.step(x,t-x,v,N)
                ans[s]=v if vector else v[0,0];x=t;d=min(float(s),1-float(s))
        return ans

    def left(self,a,b,N,solver=None):
        """Integral of t^(a-1) (1-t)^(b-1) y(t) from 0 to 1/2."""
        I=eye(self.A.nrows())
        A=self.A+I*a
        V=self.v*half**(a+b)
        J=0*self.v
        T=self.B+I*b
        for n in range(N-1,-1,-1):
            v=solver(a+n,V+T*J) if solver else (A+I*n).solve(V+T*J)
            J=((J+v)/2).mid()
        return J*2

    def beta(self,a,b,N):
        return (self.left(a,b,N)+self.flip().left(b,a,N))[0,0]

def gauss(a,b,c):
    a,b,c=C(a),C(b),C(c)
    v=half.hypgeom_2f1(a,b,c)
    d=half.hypgeom_2f1(a+1,b+1,c+1)*(half*a*b/c)
    return Sys(Mat([[0,1],[0,1-c]]),Mat([[0,0],[-a*b,c-1-a-b]]),Mat([[v],[d]]))

if __name__=='__main__':
    ctx.prec=192
    a,b,c,d,e=map(C,['1.34','2.43','3.66','-1.38','1.55'])
    T=gauss(a,b,c)
    vals=['.01','.1','.5','.9','.99']
    for N in [34,64,92]:
        S=T.euler(d,e,N)
        print(N)
        for z,y in S.values(vals,N).items():
            ref=C(z).hypgeom([a,b,d],[c,d+e])*B(d,e)
            print(z,(y-ref).str(5))

