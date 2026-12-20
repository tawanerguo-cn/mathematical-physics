"""Check X,Y,a on original FFF/i1 terms with a hard 11 mask."""
from v20jric_dx import *
from v20jpent_full import fullterms
from v20jric_p import part
from v20rvjet_rat import beta
from v20rvjet_euler import P
from collections import Counter
PENT=((3,9,11),(3,10,11),(3,11))
T=X+Y

def model(j):
    I=s.eye(2);M=s.Matrix([[0,0],[-1,1]]);N=s.Matrix([[0,0],[1,-2]])
    F=[(X,(4-3*(j==0))*I),(Y,(4-3*(j==1))*I),(S,-8*I+M),(1+a,-I+M),(a,-M-N),(D0,2*I+N),((Ly,Lx,T)[j],-3*I)]
    if j!=2:
        F=[(v,s.kronecker_product(q,I))for v,q in F]
        B0=s.kronecker_product(I,s.Matrix([[0,0],[1,-1]]))
        B1=s.kronecker_product(I,s.Matrix([[0,0],[-1,-2]]))
        i,k=(X,Y)if j==0 else (Y,X)
        F+=[(i,B0),(k,B1),(D0,B1),(1+(1+a)*k,-B0-B1),(T,-B0-B1)]
    return F
@lru_cache(None)
def dpart(n):
    # S I_n in units of B(b,b)*(1+a)^(-b)
    if n==-1:return [(0,0,0,0,0,R(1)),(1,-1,0,1,0,R(1))]
    J=[(s0,u,v+1,w-1,k,q)for s0,u,v,w,k,q in dpart(n-1)]
    J.append((0,0,1,-1,-n,-rf(b,n)/rf(2*b,n)))
    return J
@lru_cache(None)
def gauss(j,p,m):
    J=2-p-m
    assert j in (0,2) and J>=0
    d=int(j==0)
    out=[]
    for k in range(J+1):
        a0=2-m-k
        z0=(-1)**(J-k)*comb(J,k)*poch(2,-1)/poch(2-k,-1)
        for n in range((a0 if d else m)+1):
            cf=z0*down(a0-3*(1-d)*b,n)*rf(3*d*b-m,n)*poch(2-k-n,-2)
            if cf:out.append(((n,J-k,a0-n,k+n-2,m-n),cf))
    return out

def weights1(c,E,j,only=None):
    pref=norm()[0]*2/b
    for pw,nu,eta,A0,val in fullterms(c,E,1,j):
        p,q,m,i,y,w,V,W,e,g=map(int,pw)
        u,l,r=map(int,nu)
        if only is not None and g!=only:continue
        assert not eta and not q and A0==1+g and u==g and V>=0 and W>=0
        if g:
            assert not l and not r and j!=1
            z0=-pref*val/(4*b-2)
            data=gauss(j,p,m)
        else:
            assert p==-1 and not m
            z0=pref*val*(1/b if j!=2 else -1/(2*b))
            data=[((0,0,-1,0,0),R(1))]
        for (t,k,t0,d0,ly),cf in data:
            for slot,ak,sk,dk,bk,z in dpart(l+r-g):
                fields=((X,i-(j==0)+1-g),(Y,y-(j==1)+1-g+t),(1+Y,V),(1+X,W),
                        (T,e+t0),(S,-2-2*(1-g)-i-y-w-V-W-e+sk),(D0,d0+dk),
                        (1+a,bk),(a,k+l+ak),(Ly,ly))
                yield tuple((q,n)for q,n in fields if n),slot if j==2 else slot*2+1-g,z0*cf*z
@lru_cache(None)
def build(j):
    order='aXY'if j==1 else 'aYX'
    U=Push(model(j),order[2],[(T,None),(Y if j==1 else X,None)])
    V=Push(U.next,order[1],extra=[(X if j==1 else Y,None)],endpoint=0)
    G=[U,V]
    W=seed()
    if j!=2:W=[s.kronecker_product(x,s.Matrix([1,1]))for x in W]
    W=axis(U,W,order=order)
    from v20jpent_seed import start0,plus,project,endpoint
    post,left,right,total=start0(V,W,order=order)
    addL,vL=endpoint(V.M[0],left);addR,vR=endpoint(total,right)
    assert not any(vR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for w in post:plus(w[k],addR[k],-1)
    W=project(V,post,vL)
    from v20jpent_finala import Integrals
    I=Integrals(G,W)
    return G,I
def calc(c,E,j,only=None):
    G,I=build(j)
    data=list(weights1(c,E,j,only))
    if not data:return {i:s.S.Zero for i in range(-6,2)}
    U=pack(data,3)
    for e in G:
        U=(FastEuler if e is G[0]else Taylor)(e).run(U)
        print('after',e.name,shape(U),flush=True)
    weight=I.contract(U)
    rr=reg(gamma_key())
    return {j:s.expand(sum(rr[i]*weight[j-i]for i in range(min(len(rr),7+j))))for j in range(-6,2)}
def main():
    for E in PENT:
        out=[calc('FFF',E,j)for j in range(3)]
        old=json.loads((results/('v20jric_FFF_'+'_'.join(map(str,E))+'_cut1.json')).read_text(encoding='utf8'))
        d={k:s.expand(sum(v[k]for v in out)-s.sympify(old[str(k)]))for k in out[0]}
        print('total',E,d,flush=True)
        (results/('v20jric_audit4_i1_'+'_'.join(map(str,E))+'.json')).write_text(json.dumps(dict(by_det=out,difference=d),indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':main()
