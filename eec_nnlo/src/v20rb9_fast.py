"""Combine Laurent polynomials before each Euler transform. Last transform only needs half-point moments."""
from v20rb9 import *
from v20rv_fuchs import blocks,eye,stack

def moment(f,a,D,N):
    # D[k,r,s] times x^(k+r) int t^(a+k-1) f(xt) dt.
    # Returns (f,J_m) and rows x^k (1-x)^j.
    d=f.A.nrows()
    nr=next(iter(D.values())).nrows()
    I=eye(d)
    m=max(i for i,r,s in D)
    a=C(a)
    W=defaultdict(lambda:Mat(nr,d*2))
    T=defaultdict(lambda:defaultdict(lambda:Mat(nr,d)))
    for (i,r,s),v in D.items():T[i][r,s]+=v
    Z=Mat(nr,d)
    for k in range(min(T),m):
        X=(f.A+(a+k)*I).inv()
        L=X*(f.A+f.B+(a+k+1)*I)
        for (r,s),v in T.pop(k).items():
            W[k+r,1,s]+=Mat([p+q for p,q in zip((v*X).tolist(),Z.tolist())])
            T[k+1][r,s]+=v*L
    for (r,s),v in T[m].items():
        W[m+r,0,s]+=Mat([p+q for p,q in zip(Z.tolist(),v.tolist())])
    z=f.euler(a+m,1,N).v
    F=Sys(blocks(f.A,0*I,I,-(a+m)*I),blocks(f.B,0*I,0*I,0*I),
          stack(f.v,Mat(z.tolist()[:d])))
    return F,dict(W)

def second(f,a,b,D,N):
    # The second Euler parameter b=h is not one. The two-step recurrence
    # ends at J_m,J_(m+1), recovered from the standard Fuchs companion.
    nr=next(iter(D.values())).nrows()
    I=eye(f.A.nrows())
    m=max(i for i,r,s in D)
    Z=lambda:Mat(nr,I.nrows())
    T=defaultdict(lambda:defaultdict(Z))
    for (i,r,s),v in D.items():T[i][i+r]+=v
    for k in range(min(T),m):
        A=(a+k)*I+f.A
        V=A.inv()
        L=I+b*V
        H=I+V*(f.B+I)
        P=H+b*V
        for j,Y in T.pop(k).items():
            T[k+1][j]+=Y*L
            T[k+1][j+1]+=Y*H
            T[k+2][j+1]-=Y*P
    A=(a+m)*I+f.A
    V=(A+f.B+b*I).inv()
    X=V*A
    Y=V*f.B
    F=f.euler(a+m,b,N)
    T0,T1=T[m],T[m+1]
    W=defaultdict(Z)
    for k,U in T1.items():
        T0[k]+=U*X
        W[k]+=U*Y
        W[k-1]-=U*Y
    return F,{(k,0,0):Mat([p+q for p,q in zip(T0[k].tolist(),W[k].tolist())])for k in set(W)|set(T0)}

def stage(base,G,offset,h,N,reg=0):
    keys=sorted({i for row in G.values()for i,j in row})
    mark={v:i for i,v in enumerate(keys)}
    eta=2*h+1
    L=4*h-2
    j0=min(t[0] for t in G)
    d=base.A.nrows()
    D=defaultdict(lambda:Mat(len(keys),d))
    for (j,u,al,s,inv),row in G.items():
        assert inv==0 and u==0
        Y=Mat(len(keys),d)
        for (k,i),v in row.items():Y[mark[k],i]=v
        for n in range(j-j0+1):
            c=Y*(comb(j-j0,n)*(-1)**n)
            D[n,al,s]+=c
            D[n+1,al-1,s]-=c
    F,W=moment(base.wt(0,j0-eta),5*h-1+offset,D,N)
    j1=min(j-s for j,l,s in W)
    D=defaultdict(lambda:Mat(len(keys),2*d))
    for (j,l,s),Y in W.items():
        for n in range(j-s-j1+1):
            c=Y*(comb(j-s-j1,n)*(-1)**n)
            D[l+n,0,0]+=c
            if s:D[l+n+1,-1,0]-=c
    T,W=second(F.flip().wt(0,eta-L-h+offset+j1),L+C(reg),h,D,N)
    j2=min(j for j,l,s in W)
    out=defaultdict(lambda:Mat(len(keys),4*d))
    for (j,l,s),Y in W.items():
        assert s==0
        for n in range(j-j2+1):
            out[l+n]+=Y*(comb(j-j2,n)*(-1)**n)
    return keys,T.flip().wt(0,j2),dict(out)

def weighted(F,a,b,N,P):
    # Scalar projection at x=1/2, simultaneously for all polynomial powers.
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
    for n in range(N-1,-1,-1):
        rhs=L*j0-Z*j1+(3*j0-j1)*n
        v=(M+I*n).solve(rhs)
        j0,j1=(v/2).mid(),j0
        if n in P:out+=P[n]*(j0-j1/2)*half**n
    return out

def beta_poly(F,a,b,N,P):
    def left(Y,a,b,D):
        I=eye(Y.A.nrows())
        A=Y.A+I*a
        V=Y.v*half**(a+b)
        J=0*Y.v
        T=Y.B+I*b
        out=Mat(next(iter(D.values())).nrows(),1)
        assert max(D)<N
        for n in range(N-1,-1,-1):
            v=(A+I*n).solve(V+T*J)
            J=((J+v)/2).mid()
            if n in D:out+=D[n]*J*half**(n-1)
        return out
    W=defaultdict(lambda:0*next(iter(P.values())))
    for j,M in P.items():
        for k in range(j+1):W[k]+=M*(comb(j,k)*(-1)**k)
    return left(F,a,b,P)+left(F.flip(),b,a,W)

def outer_fast(base,G,offset,h,N,angles=('0.5',),shift=None,reg=0):
    keys,U,P=stage(base,G,offset,h,N,reg)
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=half**(4*N//5) if shift is None else C(shift)
    out=defaultdict(dict)
    for z in angles:
        if z=='M1':
            y=beta_poly(U,3*h-2+delta,5*h-1+delta,N,P)*B(h,4*h-1)
        elif float(z)==.5:
            y=weighted(U,L+delta,4*h-1,N,P)*half**(4*h-5)
        else:raise NotImplementedError(z)
        for j,k in enumerate(keys):out[k][z]=pref*y[j,0]
    return out

if __name__=='__main__':
    from v20rb9_one import project,compile1
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=258
    h=C('1.043')
    t=monotonic()
    if '--439' in sys.argv:
        from v20rb9_439 import project439,compile439
        T=data((439,));table=compile439(T);project=project439
    else:T=data((504,539));table=compile1(T)
    ref=evaluate(collect(T),h-1,145)
    print('ready',monotonic()-t,flush=True)
    for N,shift in ((85,'1e-9'),(138,'1e-16')):
        F,G=project(h,table,N)
        G=compact(G)
        print('project',monotonic()-t,flush=True)
        V=outer_fast(F,G,0,h,N,('0.5','M1'),shift)
        print('outer',monotonic()-t,flush=True)
        for k,y in V.items():print(k,y['0.5'].str(20),(y['M1']/ref[k][1]-1).str(8),flush=True)
