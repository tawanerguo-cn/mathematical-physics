"""Three dlog pushforwards for the 02,13 Jacobi pair."""
import sympy as s
from flint import fmpq_mat as Mat,fmpq_series as S,fmpq as Q,ctx
from v20jetF_ang import build,defaultdict,Counter,lru_cache
from v20jetF import results
import json,time

def delta(level,i,j):
    if i>j:
        p,k=delta(level,j,i)
        return -p,k
    if level==0:
        return {(0,1):(1,(0,0,0,0,0,0,0)),(0,2):(-1,(0,1,0,0,0,0,0)),
                (0,3):(1,(0,0,0,0,1,0,0)),(1,2):(-1,(1,0,0,0,0,0,0)),
                (1,3):(1,(0,0,0,1,0,0,0)),(2,3):(1,(0,0,0,0,0,1,0))}[i,j]
    if level==1:
        return {(0,1):(1,(0,0,0)),(0,2):(1,(1,0,0)),(0,3):(1,(2,0,0)),
                (1,2):(1,(0,1,0)),(1,3):(1,(0,1,1)),(2,3):(1,(1,1,0))}[i,j]
    return (0,1,-1)[i]-(0,1,-1)[j],()

def push(U,H,level):
    d=U[0].rows
    W=[s.diag(*([m]*len(U))) for m in H]
    for i in range(len(U)):
        for j in range(len(U)):
            if i==j:continue
            for z,k in enumerate(delta(level,i,j)[1]):
                if k:
                    W[z][d*i:d*(i+1),d*i:d*(i+1)]+=k*U[j]
                    W[z][d*i:d*(i+1),d*j:d*(j+1)]-=k*U[j]
    return tuple(W)

def planes():
    I=s.eye(4);Z=s.zeros(4)
    a=s.Matrix([[1,0,0,0],[0,1,0,0],[1,0,0,0],[0,1,0,0]])
    c=s.Matrix([[0,0,0,0],[-1,-2,0,0],[0,0,0,0],[0,0,0,0]])
    R=I.copy();R.row_swap(1,2)
    return (a,c,-2*I,s.diag(-3,0,0,0)),(R*a*R,R*c*R,-2*I,Z)
@lru_cache(None)
def systems():
    A,B=planes()
    W=push(A,(6*s.eye(4),6*s.eye(4),s.zeros(4))+B,0)
    return A,W[3:],push(W[3:],W[:3],1)

def add(v,u):return tuple(a+b for a,b in zip(v,u))
def mul(k,u):return tuple(i*k for i in u)

@lru_cache(None)
def decomp(level,P):
    neg=[i for i,m in enumerate(P)if m<0]
    pos=[i for i,m in enumerate(P)if m>0]
    if len(pos)+len(neg)<=1 and (not pos or pos[0]==0):
        i=neg[0] if neg else 0
        return {(i,P[i],(0,)*(7,3,0)[level]):Q(1)}
    ans=defaultdict(Q)
    def insert(K,w,k):
        for (i,n,t),v in decomp(level,tuple(K)).items():ans[i,n,add(k,t)]+=w*v
    if len(neg)>=2:
        i,j=neg[:2]
        a,k=delta(level,i,j)
        U=list(P);U[j]+=1
        insert(U,Q(1,a),mul(-1,k))
        U[i]+=1;U[j]-=1
        insert(U,Q(-1,a),mul(-1,k))
    else:
        i=neg[0] if neg else 0
        j=next(j for j in pos if i!=j)
        a,k=delta(level,i,j)
        U=list(P);U[j]-=1
        insert(U,a,k)
        U[i]+=1
        insert(U,1,mul(0,k))
    return {k:v for k,v in ans.items() if v}

def reduce_once(level,sys,T):
    d=sys[0].rows
    M=[Mat([[int(v)for v in row] for row in u.tolist()])for u in sys]
    def blank():return S([])
    @lru_cache(None)
    def operator(i,n):
        W=M[i] if n<0 else sum(M,Mat(d,d))
        out=defaultdict(list)
        for j,H in enumerate(M):
            if i==j: continue
            L=H*Q(-1,n+1)
            V=[L]
            for _ in range(5):
                L=(W*L)*Q(-1,n+1)
                V.append(L)
            for r in range(d):
                for c in range(d):
                    p=[w[r,c] for w in V]
                    if any(p):out[r].append((j,c,S([0]+p)))
        return out
    @lru_cache(None)
    def rec(i,n,k):
        if n==-1:return {(i,k,(0,)*(7,3,0)[level]):S([1])}
        ans=defaultdict(blank)
        for j,y,q in operator(i,n)[k]:
            P=[0]*len(M)
            P[i]=n+1
            P[j]=-1
            for (l,r,g),w in decomp(level,tuple(P)).items():
                if (l,r)==(i,n):
                    assert n>=0 and w==1 and not any(g)
                    continue
                for (m,c,t),v in rec(l,r,y).items():ans[m,c,add(t,g)]+=q*w*v
        return {k:v for k,v in ans.items() if v.coeffs()}
    D=defaultdict(blank)
    for (key,row,K),v in T.items():
        n=(7,3,0)[level]
        for (i,p,g),w in decomp(level,K[n:]).items():
            D[key,row,i,p,add(K[:n],g)]+=w*v
    out=defaultdict(blank)
    for (key,row,i,p,H),v in D.items():
        if v.coeffs():
            for (j,z,K),w in rec(i,p,row).items():
                out[key,j*d+z,add(H,K)]+=v*w
    return {k:v for k,v in out.items() if v.coeffs()}

def reduced():
    T=build()
    ctx.cap=7
    T={(key,g,K):v*(-1)**(K[1]%2) for (key,g,K),v in T.items()}
    for j,L in enumerate(systems()):
        T=reduce_once(j,L,T)
        print(j,len(T),len(L),flush=True)
    return {(key,g):v for (key,g,K),v in T.items()}

if __name__=='__main__':
    start=time.monotonic()
    P=systems()[-1]
    print([w.eigenvals()for w in P],flush=True)
    T=reduced()
    obj=[[n,J,i,[str(v[k]) for k in range(7)]]for ((n,J),i),v in sorted(T.items())]
    (results/'v20jetF_dlog.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    print('seconds',time.monotonic()-start,Counter(k//64 for j,k in T))
