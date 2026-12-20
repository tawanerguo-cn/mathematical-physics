"""Block triangular solves for Euler moments of the four-corner system.

The nested Euler companion matrices inherit a zero block in each residue.
Only use exact zero structure. A dense or odd residual block uses FLINT.
"""
from v20rb9_fast import eye,Mat,C,R,B,half,Sys,stage,second
from collections import defaultdict
from math import comb

def solver(M):
    n=M.nrows()
    rows=M.tolist()
    if all(v.is_zero() for i,row in enumerate(rows)for j,v in enumerate(row)if i!=j):
        diag=[rows[i][i]for i in range(n)]
        if all(v.is_zero()for v in diag):return lambda t,y:y/t
        return lambda t,y:Mat(n,1,[u/(v+t)for u,v in zip(y.entries(),diag)])
    I=eye(n)
    if n<=8 or n%2:return lambda t,y:(M+t*I).solve(y)
    m=n//2
    topright=any(not v.is_zero()for row in rows[:m]for v in row[m:])
    bottomleft=any(not v.is_zero()for row in rows[m:]for v in row[:m])
    if topright and bottomleft:return lambda t,y:(M+t*I).solve(y)
    a=solver(Mat([r[:m]for r in rows[:m]]))
    d=solver(Mat([r[m:]for r in rows[m:]]))
    if topright:U=Mat([r[m:]for r in rows[:m]])
    if bottomleft:V=Mat([r[:m]for r in rows[m:]])
    def solve(t,y):
        v=y.entries()
        p=Mat(m,1,v[:m]);q=Mat(m,1,v[m:])
        if topright:
            q=d(t,q)
            p=a(t,p-U*q)
        else:
            p=a(t,p)
            q=d(t,q-V*p if bottomleft else q)
        return Mat(n,1,p.entries()+q.entries())
    return solve

def beta_block(F,a,b,N,P):
    def left(Y,a,b,D):
        solve=solver(Y.A)
        V=Y.v*half**(a+b)
        J=0*Y.v
        T=Y.B+eye(Y.A.nrows())*b
        out=Mat(next(iter(D.values())).nrows(),1)
        assert max(D)<N
        for n in range(N-1,-1,-1):
            v=solve(a+n,V+T*J)
            J=((J+v)/2).mid()
            if n in D:out+=D[n]*J*half**(n-1)
        return out
    W=defaultdict(lambda:0*next(iter(P.values())))
    for j,M in P.items():
        for k in range(j+1):W[k]+=M*(comb(j,k)*(-1)**k)
    return left(F,a,b,P)+left(F.flip(),b,a,W)

def weighted_block(F,a,b,N,P):
    A=F.A
    I=eye(A.nrows())
    D=F.B-I
    X=D-A;Y=-A-D
    v=F.v*2
    last=0*v
    u=B(a+N,b)
    j0=v*u
    j1=v*(u*(a+N)/(a+N+b))
    for i in range(1,N):
        w=(X*v+Y*last+last*(i-2))/i
        last,v=v,w.mid()
        u=u*(b+i-1)/(a+N+b+i-1)
        j0+=v*u
        j1+=v*(u*(a+N)/(a+N+b+i))
    M=A+I*a
    L=3*M+I*(2*b+1)+D
    Z=M+D+I*(b+1)
    out=Mat(next(iter(P.values())).nrows(),1)
    assert max(P)<N
    solve=solver(A)
    for n in range(N-1,-1,-1):
        rhs=L*j0-Z*j1+(3*j0-j1)*n
        v=solve(a+n,rhs)
        j0,j1=(v/2).mid(),j0
        if n in P:out+=P[n]*(j0-j1/2)*half**n
    return out

class Companion(Sys):
    def euler(self,a,b,N):
        return super().euler(a,b,N,solver=solver(self.A))

def block(base,G,offset,h,N,angles=('0.5',),shift=None,reg=0,steps=None):
    keys,U,P=stage(base,G,offset,h,N,reg)
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=half**(4*N//5) if shift is None else C(shift)
    out=defaultdict(dict)
    if 'M1'in angles:
        y=beta_block(U,3*h-2+delta,5*h-1+delta,N,P)*B(h,4*h-1)
        for j,k in enumerate(keys):out[k]['M1']=pref*y[j,0]
    if set(angles)<={'0.5','M1'}:
        if '0.5'in angles:
            y=weighted_block(U,L+delta,4*h-1,N,P)*half**(4*h-5)
            for j,k in enumerate(keys):out[k]['0.5']=pref*y[j,0]
        return out
    U=Companion(U.A,U.B,U.v)
    F,Y=second(U,L+delta,4*h-1,{(k,0,0):v for k,v in P.items()},N)
    fixed=[z for z in angles if z not in ('M1','C_parameter')]
    # Intermediate companion columns can grow as z^(-m), even though the
    # projected observable is regular at interior z. The last continuation
    # needs its own truncation, well beyond that for the half-point.
    steps=steps or max(640,2*N+128)
    for z,V in F.values(fixed,steps,vector=True).items():
        x=C(z)
        row=sum((w*V*x**k for (k,r,s),w in Y.items()),Mat(len(keys),1))
        norm=pref*x**(2*h-3)*(x*(1-x))**(h-1)
        for i,key in enumerate(keys):out[key][z]=norm*row[i,0]
    if 'C_parameter'in angles:
        lo=min(k for k,r,s in Y)
        W={k-lo:w for (k,r,s),w in Y.items()}
        dreg=7*delta if reg and (C(reg)-2*delta).contains(0) else 2*delta
        row=beta_block(F,3*h-2+lo+dreg,h+1+dreg,steps+32,W)
        for i,key in enumerate(keys):out[key]['C_parameter']=6*pref*row[i,0]
    return out

if __name__=='__main__':
    from v20rb14_Dcache import cached,fast,transferD,root
    from v20rrsum_eval import euler
    from v20rv_fuchs import gauss,ctx
    from v20rb9_fast import outer_fast
    import time,sys,json
    ctx.prec=640
    h=C('1.0012','.0009')
    F=gauss(2*h-1,h+2,4*h+1)
    W={(1,0,-1,1,0):{(0,1):C(5)},(2,0,0,0,0):{(0,0):C(2)}}
    for angles in [('0.5','M1'),('0.01','0.5','0.9','C_parameter')]:
        v=block(F,W,0,h,90,angles,'1e-16','1e-17')
        u=(outer_fast if 'M1'in angles else euler)(F,W,0,h,90,angles,'1e-16','1e-17')
        err=max(float(abs((x-u[k][z])/(1+abs(x))))for k,row in v.items()for z,x in row.items())
        print('reference',angles,err,flush=True)
        assert err<1e-65
    if len(sys.argv)>1:
        code=sys.argv[1]
        tab=cached(code)
        vals=('0.5','M1')
        if 'grid'in sys.argv:
            from v20ledger import points
            vals=points
        h=C('1.043')
        t=time.monotonic()
        v=fast(h,tab,224,vals,'1e-11',True)
        print('fast',time.monotonic()-t,flush=True)
        path=next((root/f'build/v20rb14/Dnodes_{code}').glob('224_1.043*_1e-11.json'))
        ref=json.loads(path.read_text(encoding='utf8'))
        err=max(float(abs((x-C(*ref[c][z]))/(1+abs(x))))for (i,c),row in v.items()for z,x in row.items()if z in ref[c])
        print('versus stored direct',code,err,flush=True)
        assert err<1e-40

