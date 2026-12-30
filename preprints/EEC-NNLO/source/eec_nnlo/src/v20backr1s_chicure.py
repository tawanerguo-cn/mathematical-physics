"""Drop subdivisions at missing masses and test integrand vanishing for each color."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_chi import *
from flint import fmpq as Q,fmpq_mpoly_ctx as Ctx
from itertools import groupby
import gzip

def genuine(ext,M,coord,v):
    chart=tuple(int(j<0)for j in coord)
    H,U,F,m,Q,K=geometry(M,chart)
    P=[U,F]+[m[i]for i in (7,11)if i in ext]
    w=np.array([*map(abs,coord),*(x-v[0]for x in v[1:])])
    eq=[H[i].tolist()for i,t in enumerate(coord)if not t]
    for t in P:
        t=np.array(t)
        p=t@w
        R=t[p==min(p)]
        eq.extend((R[1:]-R[0]).tolist())
    return int(fmpz_mat(eq).rank())==len(w)-1

def polynomials(M,r,v,f,depth):
    n=len(v);c=v.index(0)
    # Set the first external scaled variable and beta_c to one.
    C=Ctx.get(tuple('h'+str(j)for j in range(4+n)))
    one=C.constant(1);g=C.gens()
    h,C0,C1,B,*z=g
    z[c]=one
    k=next(j for j,t in enumerate(r)if t)
    assert abs(r[k])==1
    W=[C0,C1];terms=[]
    for i,t in enumerate(r):
        p=one if i==k else W.pop()
        if t:
            a,b=h**abs(t)*p,one-h**abs(t)*p
            terms.extend((a,b)if t>0 else (b,a))
        else:terms.extend((p,one-p))
    X,A,Y,D,T,V=terms
    m={3:A*D,5:A*Y*V,6:D*X*T,9:A*Y*T,10:X*D*V,12:X*Y,
       7:A*V+D*T,11:A*T+D*V,13:Y,14:X,15:one}
    beta=[z[j]*h**u for j,u in enumerate(v)]
    H=sum(beta)
    F=sum(beta[i]*beta[j]*m[M[i]^M[j]]for i,j in combinations(range(n),2)
          if (M[i]^M[j]).bit_count()>1)//(h**f)
    def trunc(P):
        return C.from_dict({tuple(map(int,d)):q for d,q in P.terms()if d[0]<=depth})
    S=[]
    for j in masks[:6]:
        p=m[j];i=int(min(d[0]for d in p.monoms()))
        S.append(trunc(p//(h**i)))
    return C,one,B,h,z,trunc(F),trunc(H),S,trunc

def vanish(M,r,v,f,Y):
    depth=-min(t[0]for t in Y)
    C,one,B,h,z,F,H,S,trunc=polynomials(M,r,v,f,depth)
    dmax=max(t[4]for t in Y)
    M0=max(2*d+sum(nu)for k,j,m,nu,d,q in Y)
    @cache
    def tensor(m):
        if not any(m):return one
        a=list(m)
        for i,t in enumerate(a):
            if t:
                a[i]-=1;return trunc(S[i]*tensor(tuple(a)))
    Y0=defaultdict(lambda:defaultdict(Q))
    c=v.index(0)
    for k,j,m,nu,d,q in Y:
        q=Q(q)
        n=tuple(0 if i==c else s for i,s in enumerate(nu))
        key=(d,M0-2*d-sum(nu),tuple(m))
        Y0[key][k+depth,0,0,j,*n]+=q
    Z=defaultdict(lambda:C.constant(0))
    for (d,w,m),T in Y0.items():
        Z[d,w]+=trunc(C.from_dict(dict(T))*tensor(m))
    P=C.constant(0)
    for (d,w),T in Z.items():
        if not T:continue
        for i in range(dmax-d):T*=len(M)-2-dmax+i-B
        for i in range(d):T=trunc(T*F)
        for i in range(w):T=trunc(T*H)
        P+=T
    return {j:sum(d[0]==j+depth for d in P.monoms())for j in range(-depth,1)if any(d[0]==j+depth for d in P.monoms())}
def lines():
    with gzip.open(results/'v20backr1s_chisel.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:yield json.loads(line)

def run():
    info=json.loads((results/'v20backr1s_chi.json').read_text())
    data=list(getlines('RV'))
    out=[];counter=Counter();t0=time.monotonic()
    for i,T in groupby(lines(),lambda z:info['rows'][z[0]][0]):
        E,M,_=data[i];D=defaultdict(list)
        for q,col,Y in T:D[q,col].extend(Y)
        for (q,col),Y in D.items():
            _,chi,r,v,f,K,w=info['rows'][q]
            if not genuine(E,M,r,v):
                counter[chi,'subdiv']+=1;continue
            V=vanish(M,r,v,f,Y)
            counter[chi,'active'if V else'zero']+=1
            if V:out.append([i,q,col,chi,r,v,f,len(Y),V])
        if i%50==0:print(i,round(time.monotonic()-t0),counter,flush=True)
    print(counter,len(out),out[:3])
    (results/'v20backr1s_active.json').write_text(json.dumps(dict(summary=[[*k,n]for k,n in counter.items()],rows=out))+'\n',encoding='utf8')
if __name__=='__main__':run()
