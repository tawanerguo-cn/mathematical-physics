"""Direct transverse integral for the f^{-1} subcase E=(6,12,14)."""
from v20jreik_i2_run import *
from v20rvjet_rat import beta

E=(6,12,14)

def pieces(j):
    T=defaultdict(R)
    for pw,nu,eta,m,val in gaussian('FAA',E,2):
        p,q,f,k,l,i,v,w,d,g=map(int,pw)
        assert (p,q,f,g,eta,m)==(0,0,-1,0,0,0)
        h,r,t=map(int,nu)
        assert h==w==d==0 and v==-1
        weight=norm()[0]*val*beta((t,1),(r,1))[0]/b
        if j==0:weight*=Q(-1,2)
        if j==1:i,l=l,i
        power=(i+int(j==0),l+1,-3-i-l-k-v,r,-r,-1,v-1)
        T[power]+=weight
    return [(tuple((z,n)for z,n in zip((X,Y,S,a,1+a,D0,X+Y),pw)if n),int(j!=0),v)
            for pw,v in T.items()if v]

def connection(j):
    if not j:
        I=s.eye(1)
        return [(X,4*I),(Y,4*I),(S,-8*I),(1+a,-I),(D0,2*I),(X+Y,-3*I)]
    I=s.eye(2)
    return form(0)+[(X,-3*I),(X+Y,3*I),(Ly,-3*I)]

def six(j,rev):
    order='aXY' if rev else 'aYX'
    U=Push(connection(j),order[2],[(D0,None),(X+Y,None)]+([(X,None)]if j==2 and not rev else []))
    V=Push(U.next,order[1],[(X if rev else Ly,None)]if j==2 else [],endpoint=0)
    T=pack(pieces(j),3)
    for op in (FastEuler(U),Taylor(V)):
        T=op.run(T)
    Gk=reg(gamma_key())
    W=[s.Matrix([int(k==0)]*U.n)for k in range(len(Gk))]
    if j and rev:
        G0=reg(gamma(((1,1),(1,2)),((1,3),))[1])
        for k in range(1,len(W)):W[k][1]=s.Rational(3,2)*G0[k]
    W=axis(U,W,order=order)
    post,L0,R1,Rsum=start0(V,W,order=order)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x0 in post:plus(x0[k],addR[k],-1)
    W=project(V,post,unused)
    t=Integrals([U,V],W).contract(T)
    return {k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}

if __name__=='__main__':
    ans={}
    for j in range(3):
        u=six(j,False);v=six(j,True)
        assert all(not s.expand(u[k]-v[k])for k in u)
        print('verified',E,j,u[-4],flush=True)
        ans[j]=u
    write('v20jreik_i2_f.json',{tag(E):{'FAA':ans}})



