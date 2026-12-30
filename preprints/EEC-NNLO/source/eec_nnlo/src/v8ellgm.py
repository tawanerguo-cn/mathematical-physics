"""An exact 10-row connection for log-inserted conditional RR periods.
At h=H0=1 all five target integrals vanish. The remaining constants are elliptic.
"""
from v8ell import sample,root,LogGram,real,mp,Q,P,v,ctx,system
import sympy as sp
import json
t,h=sp.symbols('t h')
K=sp.QQ.frac_field(h)
def pol(x):return sp.Poly(x,t,domain=K)
def qrat(a):return sp.Rational(int(a.p),int(a.q))
def expr(A):return sum(qrat(a)*t**i for i,a in enumerate(A.coeffs()))
def model(shape):
    z,S,r,q,_=shape
    T=qrat(z*S/(1-z+z*S));r=qrat(r[2]);q=qrat(q[2])
    _,f,g,_=system(shape)
    W=pol(expr(f*g))
    assert W.degree()==4 and W.LC()==1
    Y=1+h*(r*q-T*t)
    D=pol(Y**2-4*h*r*q)
    A=[pol(Y-2*r*h),pol(2*r-Y)]
    return T,W,D,A
def connection(shape):
    T,W,D,A=model(shape)
    F=W*D
    def dh(U):return pol(sp.diff(U.as_expr(),h))
    Rt=F.diff();Rh=dh(F)
    inv=sp.invert(Rt,F)
    M=sp.zeros(10,10);B=[]
    # Reduce elliptic moments of t^3,t^4 through exact derivatives
    def strip(U):
        while U.degree()>=3:
            k=U.degree()-3
            g=pol(t**k*U.LC()/(k+2))
            U-=W*g.diff()+W.diff()*g*sp.Rational(1,2)
        return U
    Wp=W.diff()
    for j in range(5):
        p=pol(t**j)
        g=(Rh*p*inv)%F
        assert g%W==pol(0)
        R=(Rt*g-Rh*p).exquo(F)*sp.Rational(1,2)-g.diff()
        assert R.degree()<=4 and (R+g.diff())*2*F==Rt*g-Rh*p
        B.append(g)
        for k in range(5):M[j,k]=R.nth(k)
        L=(p*dh(D)-g*D.diff()).exquo(D)
        for i,Ai in enumerate(A):
            num=Ai*L-(p*dh(Ai)-g*Ai.diff())*2
            den=Ai*Ai-D
            H,rest=divmod(num,den)
            assert den.degree()==1 and rest.degree()<=0 and num==den*H+rest
            H=strip(H)
            for k in range(3):M[j,5+k]+=H.nth(k)
            M[j,8+i]=rest.nth(0)/den.LC()
    poles=[]
    for i,Ai in enumerate(A):
        den=Ai*Ai-D
        x=sp.cancel(-den.nth(0)/den.LC())
        poles.append(x)
        px=sp.diff(x,h)
        u=sp.cancel(px/W.eval(x))
        # d_t(sqrt(W)/(t-x)) under the integral
        A0=pol(t-x)
        H=(W.diff()*A0*sp.Rational(1,2)-W+pol(W.eval(x))+A0*Wp.eval(x)*sp.Rational(1,2)).exquo(A0*A0)
        assert H.degree()==2
        for k in range(3):M[8+i,5+k]=H.nth(k)*u
        M[8+i,8+i]=-Wp.eval(x)*u/2
    M=M.applyfunc(sp.factor)
    assert all(a.subs(h,1).is_finite for a in M)
    return M,B,poles

def boundary(shape):
    z,S,r,q,_=shape
    T=real(z*S/(1-z+z*S))
    _,f,g,_=system(shape)
    a,b,c,d=sorted(t for F in (f,g) for t in mp.polyroots([real(F[i]) for i in (2,1,0)]))
    p=real((1-r[2])*(1-q[2]))/T
    n=(c-b)/(c-a);m=n*(d-a)/(d-b);beta=n*(a-p)/(b-p)
    assert 0<n<m<1 and 0<beta<1
    C=2/mp.sqrt((c-a)*(d-b))
    K0=mp.ellipk(m);P0=mp.ellippi(n,m);E0=mp.ellipe(m)
    P1=(n*E0+(m-n)*K0+(n*n-m)*P0)/(2*(m-n)*(n-1)*n)
    K1=a*K0+(b-a)*P0
    K2=a*a*K0+(b*b-a*a)*P0+(b-a)**2*n*P1
    L=(n/beta*K0+(1-n/beta)*mp.ellippi(beta,m))/(b-p)
    return [mp.zero]*5+[C*w for w in (K0,K1,K2,L,L)]
def fmt(A):return [[str(x) for x in row] for row in A.tolist()]

from flint import acb,acb_poly,arb
def numerics(M):
    data=[]; poles=set()
    def poly(u):return sp.Poly(u,h,domain=sp.QQ)
    def convert(A):
        return P([Q(int(c.p),int(c.q)) for c in reversed(A.all_coeffs())])
    def ptoacb(P0):return acb_poly([acb(a) for a in P0.coeffs()])
    for i in range(10):
        if i in (5,6,7):
            data.append(None)
            continue
        row=[(j,poly(a),poly(b)) for j,x in enumerate(M[i,:]) if x!=0 for a,b in [x.as_numer_denom()]]
        D=poly(1)
        for j,a,b in row:D=D.lcm(b)
        den=convert(D)
        for p,k in den.complex_roots():
            assert p.imag.is_zero()
            poles.add(float(p.real))
        data.append((ptoacb(den),[(j,ptoacb(convert(a*D.exquo(b)))) for j,a,b in row]))
    return data,poles

def step(data,y,h0,h1,N):
    # Scalar denominator per row, h=h0+(h1-h0)w. Retain midpoints for transport.
    dh=h1-h0;X=acb_poly([h0,dh])
    grouped=[]
    for r in data:
        if r is None:
            grouped.append(None)
            continue
        D,entries=r
        t=D(X).coeffs()
        grouped.append((1/t[0],t,[(j,(dh*A(X)).coeffs()) for j,A in entries]))
    Y=[[x] for x in y]
    for n in range(N):
        later=[]
        for i,row in enumerate(grouped):
            if row is None:later.append(acb(0));continue
            inv,d,coeff=row
            u=acb(0)
            for j,a in coeff:
                if j in (5,6,7):
                    if n<len(a):u+=a[n]*Y[j][0]
                    continue
                f=Y[j]
                for k in range(min(n+1,len(a))):
                    u+=a[k]*f[n-k]
            for k in range(1,min(n+1,len(d))):
                u-=d[k]*(n+1-k)*Y[i][n+1-k]
            later.append(u*inv/(n+1))
        for f,x in zip(Y,later):f.append(x)
    y=[sum(f).mid() for f in Y]
    assert all(a.is_finite() for a in y)
    return y

def check(M,bdy,targets):
    data,poles=numerics(M)
    z0,S0,*_=sample(5);T=z0*S0/(1-z0+z0*S0)
    y=[acb(mp.nstr(b,67)) for b in bdy]
    ans={};on=acb(1)
    N=96
    for val in targets:
        z=Q(val)
        target_h=acb((1-z)/(1-T))
        # Follow a continuous arch, then branch to each real target.
        def move(y,start,end):
            curr=start;n=0
            while True:
                dist=float(abs(end-curr))
                R=min(float(abs(curr-p)) for p in poles)
                last=dist<=R/4
                nxt=end if last else curr+(end-curr)*(R/(4*dist))
                n+=1
                assert n<1000
                y=step(data,y,curr,nxt,N)
                if last:return y,n
                curr=nxt
        mid=target_h+target_h*(1-target_h)*acb(0,1)/2
        y,n=move(y,on,mid);on=mid
        out,m=move(y,mid,target_h)
        fibre=LogGram(sample(z=z),280)
        tar=[fibre.integrate(v**j,P([1]))[0] for j in range(5)]
        assert all(x.rel_accuracy_bits()>90 for x in tar)
        err=max(abs(w-x)/(1+abs(x)) for w,x in zip(out[:5],tar))
        print(val,n,m,tar[0].str(15),err.upper().str(8),flush=True)
        ans[val]=dict(log_periods=[x.str(42) for x in tar],transported=[x.str(42) for x in out[:5]],max_scaled_difference=err.upper().str(8),steps=[n,m],order=N)
    return ans
def run():
    mp.dps=70;ctx.prec=512
    shape=sample()
    M,B,poles=connection(shape)
    print('connection ready',flush=True)
    bdy=boundary(shape)
    targets=('23/50','1/2','3/5','3/4','9/10','19/20','99/100')
    out=check(M,bdy,targets)
    assert max(arb(x['max_scaled_difference']) for x in out.values())<arb('1e-36')
    obj=dict(warning='Conditional log periods only, h=H0=(1-z)/(1-T).',
        shape=str(shape),basis=['J'+str(i) for i in range(5)]+['K0','K1','K2','U0','U1'],
        M=fmt(M),B=[[str(sp.factor(w.nth(j))) for j in range(6)] for w in B],poles=list(map(str,poles)),
        initial_h1=list(map(lambda x:mp.nstr(x,55),bdy)),checks=out)
    (root/'results/v8ellgm96.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':run()
