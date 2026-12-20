# The H4(r) conditional-angle result in this module is retained only for the discrepancy test.
# The physical assembly uses v20jpent_xr.py for cut 2, detector 02.
"""Remaining FAA detector 02 branch of contraction 2."""
from v20jpent_rw import *
from v20hard import _private
from v20jpent_last import last
from v20rvjet_ireduce import diffroot as olddiff
from v20jpent_cross import moments2
from v20jpent_allzero import results
import sys,json

def specialdiff(stage,i,j):
    if stage or 4 not in (i,j):return olddiff(stage,i,j)
    if i==4:
        z,x=specialdiff(stage,j,i);return -z,x
    # W poles 0,1,u,1-u,-rho where rho=t(1-u)/(1-t). u is never needed.
    return 1,{0:(1,-1,0,1,0,0,0),1:(0,-1,0,0,1,0,0),3:(0,-1,0,1,0,0,0)}[i]
def zsystem(tag,full=False):
    # v branch h=H4(w)-1. z branch H=H4(-w/rho), h here means H itself.
    L,R0,G,H,D,F=map(lift,ai(1))
    I=s.eye(4);zz=int(tag=='z')
    C=A-B if zz else A
    M=(L+4*I+kron(C,J),R0+I+kron(B,J)*(1-zz),D,F,kron(B,J)*zz)
    d=8+2*zz;E=s.eye(d)
    X=[E[:4,:],E[4:8,:],s.zeros(4,d),s.zeros(4,d),E[8:,:].col_join(s.zeros(2,d))if zz else s.zeros(4,d)]
    T0=-M[0]*X[0]-M[1]*X[1]-M[4]*X[4]
    for i in (1,3):X[3][i,:]=T0[i,:]/M[3][i,i]
    ext=(2*I,5*I,G+I,H+4*I,-8*I)
    out=[]
    for k,S in enumerate(ext):
        if zz:S-=kron(A,J)*[1,-1,0,1,0][k]
        def row(i):
            V=S*X[i]
            for l in (0,1,3,4):
                if i!=l:V+=M[l]*(X[i]-X[l])*specialdiff(0,i,l)[1][k]
            return V
        m=row(0).col_join(row(1))
        if zz:m=m.col_join(row(4)[:2,:])
        out.append(m)
    Z0=[x.extract([0,1,5],[0,1,5])for x in xp(True)]
    E=[kron(g,s.eye(3))+kron(s.eye(d),t)for g,t in zip(out,Z0)]
    if full:return E
    U=E[2:];d=3*d
    T=[s.diag(*(3*[h]))for h in (E[0]+E[4],E[1],s.zeros(d))]
    for i in range(3):
        for l in range(3):
            if i==l:continue
            for k,h in enumerate(deltai(1,i,l)[1]):
                if h:
                    T[k][i*d:(i+1)*d,i*d:(i+1)*d]+=h*U[l]
                    T[k][i*d:(i+1)*d,l*d:(l+1)*d]-=h*U[l]
    return M,X,U,T
def zini(tag):
    if tag=='v':
        v=atw0()
        for i,e in enumerate(sinfac(1)):
            z=s.Matrix(v[i][:24,:])
            z[18:24,:]-=kron(s.Matrix([4*e,-4*e]),s.Matrix([1,1,0]))
            v[i]=z
        return v
    _,_,d0,d1=bndw(1,True,True)
    base=bndw(1,True)
    S=[4*t for t in sinfac(4)]
    c=[s.S.Zero,s.S.Zero]+[2**(k-1)*s.zeta(k)for k in range(2,N+1)]
    w0=[s.expand(sum(S[m]*c[k-m]for m in range(k+1))+S[k]*(1-k)/4)for k in range(N+1)]
    w1=[s.Matrix([s.S.Half,s.S.Half])*int(k==0)+d1[k].extract([0,2],[0])for k in range(N+1)]
    w1=timesv(w1,S)
    ini=[]
    for i,y in enumerate(base):
        tmp=(y[0],y[2],w0[i],w0[i],y[3],y[5],*w1[i],y[0]-S[i]/4,y[2]-S[i]/4)
        ini.append(kron(s.Matrix(tmp),s.Matrix([1,1,0])))
    return ini
_mod=_private('v20rvjet_ireduce')
_mod.diffroot=specialdiff
class ZEuler(_mod.IEuler):
    def __init__(self,tag):
        U,Y,Z,T=zsystem(tag)
        self.U,self.Y,self.Z,self.T=U,Y,Z,T
        self.M=[tuple(map(mat,V))for V in (U,Z,T)]

    def boundary(self,tag):
        W=moments(self.Z[0],self.Z[1],zini(tag))
        return [g.col_join(s.zeros(g.rows//2,1))for g in W]
@lru_cache(None)
def qp(p,q):
    if q>=0:return angular(1,p,q,1)
    assert q==-1
    if p:return plus(qp(p-1,q),qm(qp(p-1,0),-1))
    G0=angular(1,0,0,1);G1=angular(1,1,0,1)
    return qm(plus(G0,mm(G0,-2),G1,dmul(qm(ix(2),-1,j=-1))),j=-2)
def datafull():
    D=defaultdict(R)
    for pw,nu,eta,A0,h,z in last(2,1):
        p,q,f,x,y,r,v,w,d,g=pw
        n=r+1;l=y;h0=x+1
        pw0=(1+p+q+h0-2*g,1+f+n+l+v-2*g,-g,h0-g,-2-h0-n-l-v+2*g)
        key=(1,pw0,n,l,0,p,q,g,tuple(nu),eta,A0)
        D[h,key]+=z
        if h in ('r','v'):D[0,key]+=z
    return {a:{k:v for (g,k),v in D.items()if g==a and v}for a in (0,'v','r','z')}
def wa(raw,h):
    from v20jpent_cross import atoms
    D={}
    for power,r,y,d,p,q,g,G,coeff,L in atoms(raw,1):
        for (i,k,h0,h1,l),a in qp(p,q).items():
            assert l in (0,2)and not h0
            ww=coeff*a
            for (dl,u),w in L.items():
                e=add(power,add(dl,(0,0,i,0,0)))+(0,k+r-g,y-g,h0,h1,d)
                addterm(D,(e,(2*h+l//2)*3+(0,1,5).index(u),G),cv(w*ww))
    return D
def weightfull(D,branch):
    W=wa(D[branch],1)
    if branch=='v':
        for k,y in wa(D[0],0).items():addterm(W,k,y)
    return W
def basicmoments(U,V,Y):
    from v20rvjet_afinal import split,assemble,inv
    from v20rvjet_period import word
    M=[mat(U),mat(V)]
    dim=U.rows
    a,p=inv(M[0]);d,q=inv(M[1]);K=[]
    for n in range(N+1):
        h=[defaultdict(lambda:Mat(dim,1))for _ in range(2)]
        left=split(Y[n])
        right=defaultdict(lambda:Mat(dim,1));right.update(left)
        assert all(not p*x for x in left.values())
        for m in range(n):
            for c,z in split(Y[n-m-1]).items():
                for w in product(range(2),repeat=m):
                    X=z
                    for i in reversed(w):X=M[i]*X
                    if not X:continue
                    for i in (0,1):
                        val=word((i,)+w)
                        if val:h[i][c*val]+=X
        for i,g in enumerate(h):
            for c,x in g.items():right[c]+=M[i]*x
        H=split(assemble(right,dim))
        assert all(not q*x for x in H.values()),('pole t=1',n)
        for c,x in left.items():h[0][c]+=a*x
        for c,x in H.items():h[1][c]-=d*x
        W=[assemble(t,dim)for t in h]
        assert (U*W[0]+V*W[1]).applyfunc(s.expand).is_zero_matrix
        K.append(W[0].col_join(W[1]))
    return K
def solvevz(tag,D):
    e=ZEuler(tag)
    T=weightfull(D,tag)
    X=firsth(e,T)
    Y=grouped(1,e,X)
    Z=grouped(2,e,Y)
    e.clear()
    z={(k,g):v for (p,k,g),v in Z.items()if v.length()}
    assert all(k<2*e.T[0].rows for k,g in z)
    print(tag,len(z),'val',min(v.valuation()for v in z.values()),flush=True)
    ini=e.boundary(tag)
    print(tag,'initial',flush=True)
    K=basicmoments(e.T[0],e.T[1],ini)
    write('last','cut2det1'+tag,contract2(z,K))
def solver(D):
    op=REuler();Z=results2(op,D['r'],1,1);op.clear()
    order=7-min(v.valuation()for v in Z.values())
    print('order',order,flush=True)
    F,Y=edge();print('initial verified',flush=True)
    m=_private('v20rvjet_ifinal');m.boundary_seed=lambda *q:(F,Y)
    if order>5:m.Ghalf=letter
    K=m.high(1,order)
    write('last','cut2det1r',contract2(Z,K))
if __name__=='__main__':
    D=datafull()
    for tag in (sys.argv[1:]or ['v','z','r']):
        if tag=='r':solver(D)
        else:solvevz(tag,D)


