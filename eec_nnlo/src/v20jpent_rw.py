# The H4(r) conditional-angle result in this module is retained only for the discrepancy test.
# The physical assembly uses v20jpent_xr.py for cut 2, detector 02.
"""Angular source when H(4b;r) lies on the conditional w axis of cut 2."""
from v20jpent_rpole import rpole
from v20jpent_alltwo import two_eik
from v20jric import *
from v20jric_reduce import Fast
from v20rvjet_ibnd import *
from v20hard import _private
from v20jric_exact import letter
from v20jpent_tri import write
A=s.Matrix([[0,0],[0,-4]])
B=s.Matrix([[0,0],[-4,0]])
J=s.eye(2)
def reduced(L):return L.extract([0,2],[0,2])
def lift(L):return s.diag(reduced(L),reduced(L))
@lru_cache(None)
def system_r(full=False):
    L,R0,G,H,D,F=map(lift,ai(1))
    I=s.eye(4)
    M=L+4*I+kron(A,J),R0+I,D,F,kron(B,J)
    d=10;E=s.eye(d)
    X=[E[:4,:],E[4:8,:],s.zeros(4,d),s.zeros(4,d),E[8:,:].col_join(s.zeros(2,d))]
    T0=-M[0]*X[0]-M[1]*X[1]-M[4]*X[4]
    for i in (1,3):X[3][i,:]=T0[i,:]/M[3][i,i]
    ext=(2*I,5*I+kron(A+B,J),G+I,H+4*I,-8*I-kron(A+B,J),0*I)
    out=[]
    for k,S in enumerate(ext):
        def row(i):
            R1=S*X[i]
            for l in (0,1,3,4):
                if i!=l:R1+=M[l]*(X[i]-X[l])*deltai(0,i,l)[1][k]
            return R1
        a=row(0).col_join(row(1)).col_join(row(4)[:2,:])
        out.append(a)
    idx=(0,1,4,5,8,9);base=(0,2,3,5,6,8)
    for a,m in zip(out,ws(1,True)[2]):
        assert a.extract(idx,idx)==m.extract(base,base)
        assert a.extract(idx,[2,3,6,7]).is_zero_matrix
    Z0=[x.extract([0,1,5],[0,1,5])for x in xp(True)]
    V=[kron(g,s.eye(3))+kron(s.eye(10),t)for g,t in zip(out,Z0+[s.zeros(3)])]
    if full:return V
    U=V[2:];d=30
    T=[s.diag(*(4*[h]))for h in (V[0]+V[4],V[1],V[5])]
    for i in range(4):
        for l in range(4):
            if i==l:continue
            for k,h in enumerate(deltai(1,i,l)[1]):
                if h:
                    T[k][i*d:(i+1)*d,i*d:(i+1)*d]+=h*U[l]
                    T[k][i*d:(i+1)*d,l*d:(l+1)*d]-=h*U[l]
    omitted=[3*d+3*k+h for k in [2,3,6,7]for h in range(3)]
    for m in T:
        assert m.extract([i for i in range(m.rows)if i not in omitted],omitted).is_zero_matrix
        for i in omitted:m[i,:]=s.zeros(1,m.cols)
    return M,X,U,T
def coeff_dC(C,n,c,m):
    # Derivative with respect to C of im(C,n,c,m).
    if C==1 and n==1 and m==-1:
        g=gamma(((1,1),(1,1),(1,1+c),(1,-c-C)),((1,1-C),(1,-c),(1,1+c+C)))[1]
        return [a/(1+c)**2 for a in reg(g)]
    k=-n-m
    args=[(1,1,0,1),(n,C,1,1),(1+m,1+c,0,1),(k,-c-C,-1,1),
          (1-n,1-C,-1,-1),(-m,-c,0,-1),(1+n+m,1+c+C,1,-1)]
    d=[s.S.Zero]*(N+1)
    for i,a,j,sg in args:
        if not j:continue
        for h in range(2,N+1):
            d[h]+=sg*j*(-1)**h*s.zeta(h)*a**(h-1)
        for l in range(min(i,1),max(i,1)):
            scale=sg*j*(1 if i>=1 else -1)
            if l==0:d[0]+=s.Rational(scale,a)
            else:
                for h in range(1,N+1):d[h]+=scale*s.Rational((-a)**(h-1),l**h)
    v=im(C,n,c,m)
    return [s.expand(sum(v[j]*d[i-j]for j in range(i+1)))for i in range(N+1)]
def atw0():
    b0,b1,d0,d1=bndw(1,True,True)
    seed=[s.Matrix([1,0])]+[s.zeros(2,1)]*N
    h=moments(s.diag(4,0),s.eye(2)*(-2)+B,seed)
    base=bndw(1,True)
    w0=[s.Matrix([y[1],y[1]])for y in h]
    w1=[s.Matrix([y[3],y[3]])for y in h]
    f=coeff_dC(1,0,-3,0)
    z=coeff_dC(1,0,-3,-1);r=coeff_dC(1,1,-3,-1)
    d=[s.Matrix([-a,g-e])for a,g,e in zip(f,z,r)]
    hstar=[s.S.Zero,s.S.Zero]+[-(-4)**k*s.zeta(k)for k in range(2,N+1)]
    h1=addv(w1,timesv([v.extract([0,2],[0])for v in d1],hstar),[-4*w for w in d])
    # w=1 with 1-w of order t: -4 b log(1+t(1-u)/(1-w)).
    h1=addv(h1,[s.Matrix([4*a,-4*a])for a in sinfac(1)])
    ini=[]
    for i,y in enumerate(base):
        tmp=(y[0],y[2],*w0[i],y[3],y[5],*h1[i],y[6],y[8])
        ini.append(kron(s.Matrix(tmp),s.Matrix([1,1,0])))
    return ini
def edge(*_):
    M,X,U,F=system_r()
    ini=atw0()
    W=moments(U[0]+U[3],U[1],ini)
    def adapt(y):
        vals=[0]*10
        for i,k in enumerate([0,2,3,5,6,8]):vals[[0,1,4,5,8,9][i]]=y[k]
        return kron(s.Matrix(vals),s.Matrix([1,1,0]))
    L,Z=corr(1)
    V=[]
    for a,l,z in zip(W,L,Z):
        # u=O(t), 1-w=O(t). After the u average the exponent is (2-3)b.
        w=s.Matrix(a[:30,:]+adapt(l))
        w[18:24,:]-=4*w[24:30,:]-4*a[24:30,:]
        v=s.Matrix(a[:30,:]+adapt(z))
        for k in [2,3,6,7]:v[3*k:3*k+3,:]=s.zeros(3,1)
        g=s.Matrix.vstack(w,a[30:,:],s.zeros(30,1),v)
        ck=sum((u*g[k*30:(k+1)*30,:]for k,u in enumerate(U)),s.zeros(30,1)).applyfunc(s.expand)
        assert ck.is_zero_matrix,ck
        V.append(g)
    return F,V



class REuler(Fast):
    def __init__(self):
        U,Y,Z,T=system_r()
        self.U,self.Y,self.Z,self.T=U,Y,Z,T
        self.M=[tuple(map(mat,V))for V in (U,Z,T)]
def attach2():
    d=defaultdict(R)
    for pw,nu,eta,A,h,v in rpole(2):
        d[pw,nu,eta,A,0]+=v
        if h:d[pw,nu,eta,A,1]+=v
    return [(k,v)for k,v in d.items()if v]
def data2():
    from v20jric_extra import charts
    D=defaultdict(R)
    for ((pw,nu,eta,A,h),v0)in attach2():
        p,q,f,x,y,r,v,w,d,g=pw
        for j,dt,p0,Q0 in charts((f,q,p,r,y,x,d,w,v,g),1):
            f0,q0,p0,r0,y0,x0,d0,v0a,g=p0
            n=r0+int(j!=2);l=y0+int(j!=1);h0=x0+int(j!=0)
            power=(1+p0+q0+h0-2*g+dt,1+f0+n+l+d0+v0a-2*g,-g,h0-g,-2-h0-n-l-v0a+2*g)
            assert not h or j==1
            D[h,j,power,n,l,d0,p0,q0,g,tuple(nu),eta,A]+=v0*Q0
    return [{k[1:]:v for k,v in D.items()if k[0]==h and v}for h in [0,1]]
def wh(raw):
    from v20jpent_cross import atoms
    D={}
    for power,r,y,d,p,q,g,G,coeff,L in atoms(raw,1):
        for (i,k,h0,h1,l),a in angular(1,p,q,g).items():
            assert l in (0,2) and not h0
            ww=coeff*a
            for (dl,u),w in L.items():
                e=add(power,add(dl,(0,0,i,0,0)))+(0,k+r-g,y-g,h0,h1,d)
                addterm(D,(e,(2+l//2)*3+(0,1,5).index(u),G),cv(w*ww))
    return D
def firsth(E,T):
    T=compact(T,0)
    S={}
    for (p,k,g),x in T.items():
        for (key,y),w in E.reduce(p[6:],k//3).items():
            addterm(S,(add((*p[:6],0),y),3*key+k%3,g),x*w)
    return compact(S,1)
def results2(E,raw,h,j):
    from v20jpent_cross import weights
    T=wh(raw)if h else weights(raw,j)
    X=firsth(E,T)if h else first(E,T)
    Y=grouped(1,E,X)
    if h:assert not any(k>=90 and k%30//3 in (2,3,6,7)for p,k,g in Y)
    Z=grouped(2,E,Y)
    if h:assert not any(k%120>=90 and k%30//3 in (2,3,6,7)for p,k,g in Z)
    return {(k,g):v for (p,k,g),v in Z.items()if v.length()}
def contract2(D,K):
    out=[[]for _ in range(8)]
    for (i,g),V in D.items():
        A=reg(g)
        for n,w in enumerate(V.coeffs()):
            if not w:continue
            v=s.Rational(str(w))
            assert n>=1,(i,g,n)
            for q in range(8-n):out[n+q].append(v*sum(A[u]*K[q-u][i]for u in range(q+1)))
    return {i-6:s.expand(s.Add(*q))for i,q in enumerate(out)}
def solve():
    from v20jpent_cross import moments2
    plain,rhs=data2();reg0=[]
    for j in (1,2):
        e=Fast(j);d=results2(e,plain,0,j);e.clear()
        if d:reg0.append(contract2(d,moments2(j)))
    write('rpole','cut2regular',merge(*reg0))
    op=REuler();Z=results2(op,rhs,1,1);op.clear()
    order=7-min(v.valuation()for v in Z.values())
    print('order',order,flush=True)
    F,Y=edge();print('initial verified',flush=True)
    m=_private('v20rvjet_ifinal');m.boundary_seed=lambda *q:(F,Y)
    if order>5:m.Ghalf=letter
    K=m.high(1,order)
    out=contract2(Z,K)
    write('rpole','cut2h',out)
    write('rpole','cut2',merge(out,*reg0))
if __name__=='__main__':solve()



