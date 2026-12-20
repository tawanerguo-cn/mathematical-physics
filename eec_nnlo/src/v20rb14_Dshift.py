"""Polynomial contiguous derivatives for the four divided-difference states."""
from v20rb14_Dsys import *
from v20rb7_48red import Row,monomial

def shiftD(h,params,F):
    p,a,b,dd=params
    P=2*h+1+p;A=h+a;D=h+b;d=3*h+dd;al=d+P-1
    beta=B(A,D)/B(h,h)
    T=2*P-1
    L=AP([0,1]);X=AP([1,-1])
    Z=[Row([AP([int(i==j)])for j in range(14)])for i in range(14)]
    mat=[[AP([-F.B[i,j],F.A[i,j]+F.B[i,j]])for j in range(14)]for i in range(14)]
    def theta(row):
        l,x=row.x,row.j
        out=[p*(x*L-l*X)-p.derivative()*X*L for p in row.row]
        for i,v in enumerate(row.row):
            if not v:continue
            for j,r in enumerate(mat[i]):
                if r:out[j]+=v*r
        return Row(out,l,x)
    @cache
    def phi(k):
        if k==0:return Z[0]*(beta/T)
        v=phi(k-1)
        return (v*(T-k+1)+theta(v))/(T-k)
    @cache
    def elem(k):
        if k==0:return Z[8]
        return (Z[7]-elem(k-1)*(d+k-1)).shift(1,-1)/C(k)
    @cache
    def e(k):
        return sum((elem(i)*(comb(k,i)*B(C(i+1),P-1-i))for i in range(k+1)),Z[7]*0)
    @cache
    def f(k,q=0):
        if q:return (phi(k)-H(k,q-1).shift(-1))/(d+q-1)
        if k==0:return Z[3]+Z[4]/(P-1)
        if k==1:return Z[3]
        if k==2:return Z[6]
        K=P-k
        r=(D-d-1+P)*X-(2*d+A+K)*L
        s=(1-P)*(D-d)*X-(d*(d+A)+(2*d+A)*K)*L
        v=f(k-3)*(K*(K+1)*(K+2))
        v-=f(k-2)*((r+3*K+3)*(K*(K+1)))
        v-=f(k-1)*((s-(2*K+1)*r-3*K**2-3*K-1)*K)
        v-=(phi(k-2)*(K+1)+phi(k-1)*(P+d+A-1)+phi(k)*(1-P-K)).shift(1)*K
        return v.shift(0,-1)/(K*(K+P-1)*(D-d+K))
    @cache
    def U(k,q=0):
        if k:return (f(k-1,q)-f(k,q))*(P-k)
        t=f(k,q)
        return (phi(k)-t*(d+q)).shift(1)-theta(t)-t.shift(0,1)
    @cache
    def H(k,q=0):
        return (f(k+1,q)-f(k,q))*(P-1)+U(k,q)-U(k+1,q)
    @cache
    def R(k):
        return f(k)*(A+d)+U(k)-phi(k)-e(k)*(A*beta)
    @cache
    def delta(k):
        return phi(k)-phi(k-1)+(f(k)-f(k-1))*(1-d)
    @cache
    def Y0(k):
        if k==1:return Z[11]
        if k==2:return Z[10]
        l=k-1
        v=Y1(l);m=P-k
        return (theta(v)+v*P-v.shift(0,1)*D-Y0(l)*(A+P-1-m)+R(l-1)-H(l-1)-delta(l))/m
    @cache
    def Y1(k,q=0):
        if q:
            z=Y1(k,q-1)-Y1(k+1,q-1)
            return Y1(k,q-1)+(z*(P-k-1)-H(k,q-1).shift(-1))/(d+q-1)
        if k==1:return Z[13]
        if k==2:return Z[12]
        if k==0:
            v=Y1(1)
            return (Y0(1)*(A+al)+v.shift(0,1)*D+v*(P-al-2)-R(0)+H(0)-theta(v))/(P-1)
        v=Y0(k)
        return (theta(v)+v.shift(0,1)*(P-al)-v*A+Y1(k-1).shift(0,1)*(P-k)+R(k-1)).shift(0,-1)/(P+D-d-k)
    return Y1

if __name__=='__main__':
    from v20rb14_check import np,grid,beta
    import json
    checks=[]
    ctx.prec=615
    h=5.375
    par=0,-1,0,0
    F=basisD(C(h),par,226)
    red=shiftD(C(h),par,F)
    n=76
    y,Y=grid(n,3*h,1)
    u,Z=grid(n,1,2*h-4)
    v,w=grid(n,h,h-1)
    t=(u/(1-u))[None,:,None]
    r=(v/(1-v))[None,None,:]
    y=y[:,None,None]
    P=2*h+1
    for x in (.31,.5,.68):
        L=1-x
        f=1+L*y*t
        g=1+t+x*y*t*r
        e=1+(1-x*y)*t
        D=1+L*t+x*f*r
        W=w[None,None,:]*Y[:,None,None]*Z[None,:,None]*(1+t)**(P-4)/beta(h,h)
        W*=L
        v=W*((f*g)**(-P)-e**(-P))/D
        V=F.values([str(x)],180,True)[str(x)]
        for k,q in [(0,0),(1,0),(2,0),(3,0),(4,0),(1,1),(0,2),(3,2)]:
            R=red(k,q)
            m=sum(z(C(str(L)))*v0 for z,v0 in zip(R.row,V.entries()))*L**R.x*x**R.j
            direct=float((v*f**k*y**q).sum())
            err=float(m.real)/direct-1
            print(x,k,q,err)
            checks.append(dict(x=x,k=k,q=q,system=float(m.real),quadrature=direct,relative=abs(err)))
    out=dict(scope='Powers of f and y before all outer transforms.',h=h,params=par,n=n,checks=checks)
    (root/'results/v20rb14_Dshift.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

