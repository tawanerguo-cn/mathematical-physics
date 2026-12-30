"""Pinch 0. Matrix-valued spherical convolution with one eikonal Gauss function."""
from v20jpent_tri import *
from v20rvjet_acond import gamma_series
from v20rvjet_period import moments
def Js(det):
    P=s.diag(1,0);Q=s.Matrix([[-1,1],[0,0]])
    if det==1:P,Q=Q,P
    return P,Q
def gamma_j():
    return reg(gamma(((1,1),(1,-1)))[1])
def w_init(det):
    h=gamma_j()
    return [s.Matrix([int(j==0)if det==1 else h[j],int(j==0)])for j in range(N+1)]
@lru_cache(None)
def constants(det):
    P,Q=Js(det);I=s.eye(2);a=-3
    V=moments(P+(a+1)*I,Q+4*I,w_init(det))
    ss=1 if det==2 else 0
    def branch(g,m,n):
        return gamma_series(((1,1),(1+m,1+g),(1+n,1+a),(-m-n-1,-1-a-g)),
           ((-m,-g),(-n,-a),(2+m+n,2+a+g)))
    arg0=[]
    for m0,n0 in [(0,-1),(-1,0)]:
        L,R0=branch(ss,m0,n0),branch(0,m0,n0)
        J=w_init(det)
        arg0.append([s.Matrix([s.expand(sum(L[i-k]*J[k][0]for k in range(i+1))),R0[i]]) for i in range(N+1)])
    init=[]
    for i in range(N+1):
        X,Y=V[i][:2,:],V[i][2:,:]
        init.append((-(Q+4*I)*Y).col_join(s.zeros(2,1)).col_join((a+1)*(X+arg0[0][i])).col_join(X+arg0[1][i]).col_join(-Y))
    return init
@lru_cache(None)
def spin(det):
    P,Q=Js(det);I=s.eye(2);Z=s.zeros(2);a=-3;Q=Q+3*I
    A=[[Z,a*I,Z,Z,Z],[Z,-I,Z,Z,Z],[-(a+1)*I,2*(a+1)*I,(a+1)*I+P,Z,Z],
       [-I,Z,Z,(a+1)*I+P,Z],[I,Z,Z,Z,-I-Q]]
    B=[[a*I,-a*I,-a*I,Z,Z],[Z,(a+1)*I,-Q,Z,Z],[(a+1)*I,-2*(a+1)*I,Q-(a+1)*I,Z,Z],
       [I,Z,Z,-I-P,Z],[-I,Z,Z,Z,(a+1)*I+Q]]
    return tuple(s.Matrix.vstack(*(s.Matrix.hstack(*r)for r in M))for M in (A,B))
@lru_cache(None)
def provider(det):
    A,B=spin(det);I=s.eye(10)
    U=(A+I,B+4*I,-8*I)
    F=s.diag(2*I,2*I-U[0]-U[1]),s.diag(6*I,6*I+U[1]+U[2])
    return U,push(U,F),constants(det)
def mat2(det,j):
    H=Js(det)[j]
    P=[[R(H[a,c])*b for c in range(2)]for a in range(2)]
    if j:
        for i in range(2):P[i][i]+=3*b
    return P
def E2(c):return [[c,R(0)],[R(0),c]]
def M2(*args):return [[sum((A[i][j]for A in args),R(0))for j in range(2)]for i in range(2)]
def mul(A,c):return [[x*c for x in row]for row in A]
def I2(A):return invtri(A[0][0],A[0][1],A[1][1])
def Dbase(n):return [base(n),base(n+1)]
def du(det,X):
    A,B=spin(det)
    ans=[]
    for row in X:
        out={}
        for (d,i),c in row.items():
            put(out,(d,i),d[2]*c)
            put(out,(add(d,U),i),-(d[2]+d[3])*c)
            for j in range(10):
                if A[i,j]:put(out,(d,j),R(A[i,j])*b*c)
                if A[i,j]+B[i,j]:put(out,(add(d,U),j),-R(A[i,j]+B[i,j])*b*c)
        ans.append({k:v for k,v in out.items()if v})
    return ans
def flip(X):return vecadd(X,move(X,U,-1))
@lru_cache(None)
def moment(det,n,j):
    # z^(n-3b) w^j where j=-2 means 1/(1-w)
    A=mat2(det,0);B=mat2(det,1)
    a=n-3*b;K=M2(E2(1+a+2*b),A,B)
    Y=lambda m:moment(det,n,m)
    if j==0:
        if n==-1:return move(Dbase(4),c=-1/(2*b))
        if n==0:return vec(I2(K),Dbase(0))
        x=moment(det,n-1,0);y=moment(det,n-1,1)
        v=vecadd(y,move(x,U,-1))
        z=vecadd(du(det,y),move(du(det,x),U,-1),move(flip(x),U,2*a-1+2*b))
        return vecadd(v,move(v,U,-2),move(z,c=2/(a+2*b)))
    if j>=1:
        q=Y(j-1)
        z=vecadd(vec(M2(A,E2(a+b+j)),q),move(q,U,-a),move(du(det,q),c=-1))
        return vec(I2(M2(K,E2(j))),z)
    assert j in [-2,-1]
    H=A if j==-1 else B
    def L(x):return move(x,U)if j==-1 else flip(x)
    if n==0:return move(Dbase(6 if j==-1 else 8),c=1/b)
    if n==-1:
        d=a+1
        x=vecadd(vec(M2(E2(d+2*b),mul(H,2)),moment(det,0,j)),move(Dbase(0),c=-2),move(Y(0),c=d))
        return move(x,times(U if j==-1 else V,-1),1/d)
    y=vecadd(move(L(moment(det,n-1,j)),c=a),move(vec(K,Y(0)),c=2),move(moment(det,n-1,0),c=-a))
    return vec(I2(M2(E2(a+2*b),mul(H,2))),y)
@lru_cache(None)
def plainmoment(det,i,j,n):
    if i>=0 and j>=0:
        return vecadd(*(move(moment(det,n,i+k),c=sign(k)*comb(j,k))for k in range(j+1)))
    if i==j==-1:return vecadd(moment(det,n,-1),moment(det,n,-2))
    if i==-1:
        return vecadd(*(move(moment(det,n,k-1),c=sign(k)*comb(j,k))for k in range(j+1)))
    if j==-1:
        return vecadd(moment(det,n,-2),*(move(moment(det,n,k),c=-1)for k in range(i)))
    raise ValueError((det,i,j,n))
@lru_cache(None)
def transverse(det,i,j,z,g):
    if not g:return plainmoment(det,i,j,z)
    a=z-3*b
    D=plainmoment(det,i-1,j-1,z)
    C=plainmoment(det,i-1,j-1,z-1)
    R0=plainmoment(det,i,j-1,z-1)
    M=vecadd(move(C,U),R0,move(R0,U,-2))
    # Gram = -t^2(1-t)^2 Delta/rho^2
    return move(vecadd(move(D,c=2*b+a),move(M,c=-a)),c=-1/(4*(2*b-1)))
@lru_cache(None)
def polynomial(n):
    if n==-1:return move(Dbase(0),c=1/b)
    if n==-2:return move(Dbase(2),c=-1/b)
    # Integral of w^n with weight w^(4b) (1-w)^(4b) G
    P=mat2(2,0);Q=mat2(2,1)
    K=M2(P,Q,E2(1+5*b+n));L=M2(P,E2(n+4*b))
    if not n:return move(vec(I2(K),vec(L,Dbase(0))),c=1/b)
    return vec(I2(K),vec(L,polynomial(n-1)))
@lru_cache(None)
def plain0(i,j):
    assert i>=-1 and j>=-1
    if j==-1:
        if i==-1:return vecadd(polynomial(-1),polynomial(-2))
        return vecadd(polynomial(-2),*(move(polynomial(k),c=-1)for k in range(i)))
    return vecadd(*(move(polynomial(i+k),c=sign(k)*comb(j,k))for k in range(j+1)))
@lru_cache(None)
def det0(p,q,i,j,g):
    out=[]
    for k in range(q+1):
        d=p+k
        for m0 in range(d//2+1):
            even=prod(((2*n+1)/(2+2*b-2*g+2*n)for n in range(m0)),start=R(1))
            mult=sign(k)*comb(q,k)*comb(d,2*m0)*4**m0*even*dimension(g)
            a=d-2*m0
            for z in range(a+1):
                x=plain0(i+a-z+m0-g,j+z+m0-g)
                out.append(move(x,(0,0,z+m0,a-z+m0,0),mult*comb(a,z)))
    return vecadd(*out)
@lru_cache(None)
def provider0(det):
    if det:return provider(det)
    P,Q=Js(2);I=s.eye(2)
    init=moments(P+4*I,Q+4*I,w_init(2))
    I=s.eye(4)
    U=I,I,-8*I
    F=s.diag(2*I,0*I),s.diag(6*I,-I)
    return U,push(U,F),init
def zeroth(E,subset=(0,1,2)):
    out=defaultdict(dict);n,Gn=norm()
    for det in subset:
        tab=out[det,]
        for pw,nu,eta,val in terms(E,0,det):
            assert eta==0
            p,q,f,x,y,r,v,g=pw
            A=1+g;l,k,h=nu
            L=1+l+k-A;M=1+h-A
            j,H=gamma(((A,-1),(L,1),(M,1)),((L+M,2),))
            base=basepow(det,(p,q,f-A,x,y,r,v-1,g))
            pref=n*val*j/b
            G=combine(Gn,H)
            assert l==g
            a=r+int(det!=2);d=y+int(det!=1)
            def putmoment(i,m,index,weight):
                if det:
                    if det==1:i,m,p0,q0=m,i,q,p
                    else:p0,q0=p,q
                    spec=mix(*(shift(transverse(det,i,m,p0+kk,g)[index],c=sign(kk)*comb(q0,kk))for kk in range(q0+1)))
                else:spec=det0(p,q,i,m,g)[index]
                for (ds,c),j0 in spec.items():
                    put(tab,(add(base,ds),c,G),pref*j0*weight)
            putmoment(a-1,d,0,1)
            if k:
                assert k==1
                putmoment(a,d-1,0,1)
                putmoment(a,d-1,1,-1)
    return out
def raised():
    # Add auxiliary factor u^(delta*b) through first order. Its residue is propagated with the finite part.
    A,B=spin(2);I=s.eye(10);Z=s.zeros(10)
    U0=A+I;U1=B+4*I
    left=block(U0,Z,I,U0)
    J=s.eye(20)
    U=left,s.diag(U1,U1),-8*J
    F=s.diag(2*J,2*J-U[0]-U[1]),s.diag(6*J,6*J+U[1]+U[2])
    return U,push(U,F)
def initial_lift():
    A,B=spin(2);I=s.eye(10)
    A+=I;B+=4*I
    init=constants(2)
    phi,L,R=transform(A,B)
    iA,P=inverse(A);iB=B.inv()
    C=[]
    for j in range(N+1):
        x=sum((phi[k]*init[j-k]for k in range(j+1)),s.zeros(10,1)).applyfunc(s.expand)
        y=sum((L[k]*init[j-k]for k in range(j+1)),iA*init[j]).applyfunc(s.expand)
        z=sum((R[k]*init[j-k]for k in range(j+1)),-iB*x).applyfunc(s.expand)
        res=P*init[j]
        assert (A*res).applyfunc(s.expand).is_zero_matrix
        assert (A*y+B*z+res).applyfunc(s.expand).is_zero_matrix
        C.append(res.col_join(y).col_join(s.zeros(10,1)).col_join(z))
    return C
@lru_cache(None)
def top():
    U,T=raised()
    return moments(*T,initial_lift())
def finish_lifted(tab):
    out=defaultdict(lambda:s.S.Zero)
    U,T=raised()
    E=Extended(U,T)
    terms={(p,i+10,g):v for (p,i,g),v in tab.items()}
    reduced=E.process(terms)
    print('dual IBP',len(terms),len(reduced),flush=True)
    K=top()
    for (a,g),v in reduced.items():
        w=v.series(3)
        if not w:continue
        assert min(w)>=3-N,(a,g,w)
        for m in range(0,4-min(w)):
            t=sum(reg(g)[i]*K[m-i][a]for i in range(m+1))
            for n,c in w.items():
                if n+m<=3:out[n+m-2]+=t*c
    return {j:s.expand(v)for j,v in sorted(out.items())}
if __name__=='__main__':
    top()
    for E in (14,7):
        t=time.time()
        tab=zeroth(E)
        p2=finish_lifted(tab.pop((2,)))
        write(E,'cut0',merge(newfinish(tab,provider0),p2))
        print('time',time.time()-t,flush=True)

