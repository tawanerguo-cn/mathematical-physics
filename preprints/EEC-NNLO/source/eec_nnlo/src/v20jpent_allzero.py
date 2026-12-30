"""Kummer computation of pinch 0 for the full family; independent of the spin method."""
from v20jpent_final import *
import v20jpent_full as FF
from v20rvjet_astage import grouped
from v20rvjet_aweight import cv
from v20rvjet_period import transform,inverse
from v20hard import _private
def reversed_j(det):return (2,0,1)[det]
@lru_cache(None)
def hz(n,k):
    # I_n,k = integral s^(n+b-1)/(w+s(1-w))^k ds.
    if k==0:return {(0,0,1):1/(b+n)}
    if n==0 and k==1:return {(-1,0,0):1/b}
    if n==1 and k==2:return {(-1,0,0):R(1),(0,-1,0):R(1),(0,-1,1):R(-1)}
    assert n>0
    out={}
    for (i,q,a),v in hz(n-1,k-1).items():put(out,(i,q-1,a),v)
    for (i,q,a),v in hz(n-1,k).items():put(out,(i+1,q-1,a),-v)
    return {k:v for k,v in out.items()if v}
@lru_cache(None)
def zero_eik(nu,eta,A):
    a,l,h=nu;k=1+eta
    L=2+a+l-A-k;M=1+h-A
    coeff,H=gamma(((A,-1),(L,1),(M,1)),((L+M,2),))
    result={}
    for j in range(l+1):
        for key,v in hz(1+a+j-A,k).items():put(result,key,v*sign(j)*comb(l,j))
    return coeff,H,result
def source0(c,E,det):
    if c=='FAf':
        for pw,nu,eta,u in terms(E,0,det):
            yield pw[:7]+(0,0,pw[7]),nu,eta,1+pw[7]-eta,u
    else:yield from FF.fullterms(c,E,0,det)
def term0(c,E,det):
    dest={};k,H=norm();j=reversed_j(det)
    for pw,nu,eta,A,v in source0(c,E,det):
        p,q,f,x,y,r,L,M,Z,g=pw
        ex=(x+int(j!=2),r+int(j!=1),y+int(j!=0),L-1-eta,Z,M)
        J,G=angular(j,g,(f-A,p,q))
        d,B,Y=zero_eik(nu,eta,A)
        cc,GG=k*d*v,combine(H,G,B)
        for (w,i),u in J.items():
            x0=mapx(add(w,ex))
            for (a,e,l),h in Y.items():
                put(dest,(add(x0,(0,0,a,e,0,0)),i*2+l,GG),cc*u*h)
    return {k:v for k,v in dest.items()if v}
def base0(det):
    j=reversed_j(det);L=connection(j)[1]
    E=[kron(t[:7,:7],s.eye(2))for t in L]
    for k0,k in enumerate((2,1,0)):E[k0]+=s.eye(14)*(1+3*int(j!=k))
    T0=E[1]+E[2]+E[3]
    E[1]+=kron(s.eye(7),s.diag(1,0))
    E[2]+=kron(s.eye(7),s.Matrix([[-1,1],[0,0]]))
    return T0,E[0],E[1],E[2],E[4],E[5]
def initial0(det):
    j=reversed_j(det)
    c=angular0(j)
    h=regular_gamma((1,-1),())
    return [sum((kron(c[i][:7,:],s.Matrix((h[k-i],int(i==k))))for i in range(k+1)),s.zeros(14,1)).applyfunc(s.expand) for k in range(N+1)]
class CommonEuler(BoxEuler):
    def __init__(self,j,E,Y):
        self.j=j;self.init=Y
        root=E[2:];d=E[0].rows
        F=[s.diag(*(4*[v]))for v in (E[0]+E[4]+E[5],E[1],s.zeros(d))]
        for i in range(4):
            for l in range(4):
                if i==l:continue
                for k,coeff in enumerate(delta(1,i,l)[1]):
                    if coeff:
                        F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=coeff*root[l]
                        F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=coeff*root[l]
        self.Z,self.T=root,F
        self.M=[None,tuple(map(mat,root)),tuple(map(mat,F))]
    def boundary(self):
        K=moments(self.Z[0],self.Z[1],self.init)
        return [u.col_join(s.zeros(u.rows,1))for u in K]
    def lower(self,raw):
        r={(p,k,G):cv(v)for (p,k,G),v in raw.items()}
        for stage in [1,2]:r=grouped(stage,self,r,False)
        return {(h,G):v for (pw,h,G),v in r.items()if v.length()}
def compute0(blocks,K):
    v=defaultdict(lambda:s.S.Zero)
    for (i,g),q in blocks.items():
        for n,r in enumerate(q.coeffs()):
            if not r:continue
            assert n>=7-len(K),(n,len(K))
            for h in range(7-n):
                v[n+h-5]+=s.Rational(str(r))*sum(reg(g)[l]*K[h-l][i]for l in range(h+1))
    return {i:s.expand(c)for i,c in v.items()}
def primary():
    return [(c,E)for c,E in FF.families()if all(not FF.primitive(c,E,j)[1]for j in range(3))]
@lru_cache(None)
def weight6():
    from v20kq import periods
    return periods(6)
def solve0(j,L):
    t=time.time()
    D=CommonEuler(j,base0(j),initial0(j))
    Y=D.boundary()
    print('init',j,time.time()-t,flush=True)
    blocks={}
    for c,E in L:
        src=term0(c,E,j)
        print(j,c,E,len(src),min((a.val() for a in src.values()),default=0),flush=True)
        blocks[c,E]=D.lower(src)
    D.clear()
    level=6-min(v.valuation()for r in blocks.values()for v in r.values())
    print('level',level,time.time()-t,flush=True)
    assert level<=6
    engine=_private('v20rvjet_afinal')
    engine.alternating5=weight6
    engine.boundary=lambda j0:(D,Y)
    K=engine.high(j,level)
    return {k:compute0(w,K)for k,w in blocks.items()}
def combine0(L):
    data=[solve0(j,L)for j in range(3)]
    for k in L:
        v=merge(*(r[k]for r in data))
        c,E=k
        write(E if c=='FAf' else c+'_'+'_'.join(map(str,E)),'cut0kum',v)
def remaining():
    return [(c,E)for c,E in FF.families()if not (results/('v20jpent_'+c+'_'+'_'.join(map(str,E))+'_cut0kum.json')).exists()]
if __name__=='__main__':
    if 'primary' in sys.argv:combine0(primary())
    elif 'all' in sys.argv:
        if remaining():combine0(remaining())
    else:combine0([('FAf',7),('FAf',14)])

