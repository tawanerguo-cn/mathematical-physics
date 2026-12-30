"""Rational triangularization of the finite h1 kernel; four positive-ray pushforwards."""
from v20last import *
from v20jfull_reduce import basis,descend
import time
def rowbasis(D,C,A,show=False):
    if C.nrows()<=3:return D,C,A
    n=C.nrows()
    def rr(V):
        T,k=V.rref();return rows(T,range(k))
    R=zero(0,n);buf=[]
    for b in A.values():
        buf.extend(u for u in b.tolist()if any(u))
        if len(buf)>=120:
            R=rr(join(R,Mat(buf)));buf=[]
    if buf:R=rr(join(R,Mat(buf)))
    if show:print('direct rank',n,R.nrows(),flush=True)
    while True:
        S=rr(join(R,*[R*M for M in D.values()]))
        if S.nrows()==R.nrows():break
        R=S
    j=pivot(R,R.nrows())
    if show:print('stable rank',n,len(j),flush=True)
    H={f:columns(R*M,j)for f,M in D.items()}
    assert all(H[f]*R==R*D[f]for f in H)
    return H,R*C,{x:columns(v,j)for x,v in A.items()}
def form(swap=0,N=7):
    t,z,r,l,j=ring().gens()[:5]
    f,g=(z*r,r) if not swap else (r,z*r)
    A=1+f;B=1+g;C=1+l;J=1+j;U=C*J-1
    M=zero(3);M[1,0]=1
    P=zero(3);P[2,1]=-1
    D={}
    logR=[(f,1),(g,1),(t,1),(U,1),(A,-1),(B,-1),(C,-1),(J,-1)]
    oneR=[(A*B*C*J+f*g*t*U,1),(A,-1),(B,-1),(C,-1),(J,-1)]
    for Z,H in [(logR,P),(oneR,M)]:
        for a,d in Z:add(D,a,H,d)
    pref=[(r,1),(g,1),(B,1),(C,1),(t,1),(f,-1),(U,-3),(C+g,-1),
          (C+f+g,-4),(1+t,-4),(A+f*t,-3)]
    num=[([(A,1),(1+t,1),(U,1)],1),([(l,1),(t,1)],-1)]
    for a,n in [*pref,*sum((S for S,m in num),[])]:add(D,a,zero(3))
    for a in (t,z,r,l,j):add(D,a,zero(3))
    K=Set(D)
    out={}
    for H,d in num:
        for Q0,h,a,c in [(logR,2,0,2),([],1,1,-3),(logR,1,1,-3),([],0,2,3)]:
            q,e=K.product([*pref,*H,*Q0])
            if e not in out:out[e]=zero(N+1,3)
            out[e][h,a]+=q*c*d
    return D,out
def prepare(swap=0,order=(0,4,3,2,1),show=False,N=7):
    Z=mzv(N)
    C=join(Z.base,zero(2,Z.r));D,A=form(swap,N)
    st=time.monotonic()
    for i,j in enumerate(order[:-1]):
        L=Stage(D,order[i:]);k=Set(D).lookup.get(L.x0)
        drop=k is None or all(h[k]>=0 for h in A)
        if show:print('stage',j,L.n,L.s,L.r0,L.r1,L.flags,len(A),drop,round(time.monotonic()-st,2),flush=True)
        D,C=L.advance(C,Z,drop)
        if j==2:
            A=forward(A,L,show)
            for q,ops in basis(D):
                if A:A=descend(A,q,ops,50000)
        else:A=forward(A,L,show)
        D,C,A=rowbasis(D,C,A,show)
    if show:
        print('last',C.nrows(),len(A),round(time.monotonic()-st,2),flush=True)
        for j,k in enumerate(Set(D).keys):
            print(pp(k),D[k].rank(),min(h[j]for h in A),max(h[j]for h in A),flush=True)
    return D,C,A,Z
def cachefile(swap,order,N):
    return results/('v20edgeH_%d_%s_%d.json'%(swap,''.join(map(str,order)),N))
def stored(swap=0,order=(0,4,3,2,1),show=False,N=7,refresh=False):
    path=cachefile(swap,order,N)
    if path.exists()and not refresh:
        Y=json.loads(path.read_text())
        read=lambda a:Mat([[Q(v)for v in row]for row in a])
        D={tuple((tuple(u),e)for u,e in k):read(M)for k,M in Y['D']}
        C=read(Y['C']);A={tuple(k):read(m)for k,m in Y['A']}
        return D,C,A,mzv(N)
    D,C,A,Z=prepare(swap,order,show,N)
    write=lambda a:[list(map(str,row))for row in a.tolist()]
    Y=dict(D=[[k,write(m)]for k,m in D.items()],C=write(C),A=[[k,write(m)]for k,m in A.items()])
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(Y,separators=(',',':')),encoding='utf8')
    return D,C,A,Z
if __name__=='__main__':
    for s in [0,1]:
        stored(s,show=True)
        gc.collect()
