"""Orthogonal D23 class for one cluster propagator and one or two full masses."""
from v20jetF13 import *
from v20jetF_reduce import s,add,mul,decomp
from v20jetpair_exact import beta as beta_series,gamma_ratio,mul as cmul,add as cadd,zero
from v20jetind_boundary import horizontal,beta
from v20jetF13_boundary import pseudo

def factor(i,j):
    # D index 02,03,12,13 uses i//2 for its first leg.
    a=i//2
    c=2+i%2
    p=j//2
    d=2+j%2
    u=[0]*6
    u[4]=-1
    if a==p:
        u[a]-=1
        u[1-a]+=1
    yield tuple(u),1 if a==p else -1
    v=[0]*6
    v[5]=-1
    if c==d:
        v[c]-=1
        v[5-c]+=1
    yield tuple(v),1 if c==d else -1
    yield (0,0,0,0,-1,-1),1

@lru_cache(None)
def angle(n,D):
    L=[i for i,k in enumerate(D[:4])for _ in range(k)]
    assert len(L)<=3 and D[-1]<=1
    d=n-3-sum(D)
    m=D[-1]
    assert -1<=d<=1
    e=d-3*b
    pref=b*b
    if d<0:pref/=(-2*b)
    if d>0:pref*=(1-2*b)
    for i in range(-m):pref/=b-i
    if m==1:pref*=h
    T=defaultdict(blank)
    for sig in permutations(range(len(L))):
        cycles=sum(i==j for i,j in enumerate(sig))
        if cycles<len(L):cycles+=1
        P=[list(factor(L[i],L[j])) for i,j in enumerate(sig)]
        for r in product(range(3),repeat=len(L)):
            ans=pref*h**cycles
            K=(0,)*6
            for i,j in enumerate(r):
                A,sign=P[i][j]
                ans*=sign
                K=add(K,A)
            for i,shift in ((0,e),(1,m)):
                for j in range(r.count(i)):
                    ans*= (h+shift+j)/(h+j)
            T[K]+=ans
    return clean(T)

def data(source=groups):
    out=defaultdict(blank)
    for key,extra,l,X,D,v in source():
        if min(D[:4])<0:continue
        n=key[0]
        d=n-3-sum(D)
        m=D[-1]
        for U,w in angle(n,D).items():
            a,c,p,r=[X[i]+U[i]+int(i<2)-(d if i<2 else m)for i in range(4)]
            Z=U[4]+d
            V=U[5]+m+p+r+1-extra
            for (k,i,j),y in wfactor(3-n+X[1]).items():
                j-=int(13 in key[1])
                # z,z-1,u,u-1,u-z. Independent beta for x2/(1-u).
                out[key,p+1,r+1,k,(c+i,j,Z,V,a)]+=v*b**l*w*y*(-1)**((V+j)%2)
    return clean(out)

def difference(level,i,j):
    if i>j:
        c,K=difference(level,j,i)
        return -c,K
    if level:return -1,()
    return {(0,1):(-1,(0,0)),(0,2):(-1,(1,0)),(1,2):(-1,(0,1))}[i,j]

@lru_cache(None)
def systems():
    I=s.eye(2)
    M=(-3*I,2*I,4*I)
    A=s.Matrix([[4,0],[-1,2]])
    B=s.Matrix([[0,0],[1,-6]])
    W=[s.diag(Y,Y,Y) for Y in (A,B)]
    for i in range(3):
        for j in range(3):
            if i==j:continue
            for k,p in enumerate(difference(0,i,j)[1]):
                if p:
                    W[k][2*i:2*i+2,2*i:2*i+2]+=M[j]
                    W[k][2*i:2*i+2,2*j:2*j+2]-=M[j]
    return M,tuple(W)

@lru_cache(None)
def apart(level,P):
    neg=[i for i,n in enumerate(P) if n<0]
    pos=[i for i,n in enumerate(P) if n>0]
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0] if neg else 0
        return {(i,P[i],() if level else (0,0)):Q(1)}
    out=defaultdict(Q)
    def ins(v,t,L):
        for (i,n,K),w in apart(level,tuple(v)).items():out[i,n,add(K,L)]+=w*t
    if len(neg)>1:
        i,j=neg[:2]
        c,L=difference(level,i,j)
        v=list(P)
        v[j]+=1
        ins(v,Q(1,c),mul(-1,L))
        v[j]-=1;v[i]+=1
        ins(v,Q(-1,c),mul(-1,L))
    else:
        i=neg[0] if neg else 0
        j=next(j for j in pos if i!=j)
        c,L=difference(level,i,j)
        v=list(P);v[j]-=1
        ins(v,c,L)
        v[i]+=1
        ins(v,1,mul(0,L))
    return {k:t for k,t in out.items() if t}

from flint import fmpq_mat as Mat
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
            for _ in range(6):
                L=(W*L)*Q(-1,n+1)
                V.append(L)
            for r in range(d):
                for c in range(d):
                    p=[w[r,c] for w in V]
                    if any(p):out[r].append((j,c,S([0]+p)))
        return out
    @lru_cache(None)
    def rec(i,n,k):
        if n==-1:return {(i,k,(0,)*(2,0)[level]):S([1])}
        ans=defaultdict(blank)
        for j,y,q in operator(i,n)[k]:
            P=[0]*len(M)
            P[i]=n+1
            P[j]=-1
            for (l,r,g),w in apart(level,tuple(P)).items():
                if (l,r)==(i,n):
                    assert n>=0 and w==1 and not any(g)
                    continue
                for (m,c,t),v in rec(l,r,y).items():ans[m,c,add(t,g)]+=q*w*v
        return {k:v for k,v in ans.items() if v.coeffs()}
    D=defaultdict(blank)
    for (key,row,K),v in T.items():
        n=(2,0)[level]
        for (i,p,g),w in apart(level,K[n:]).items():
            D[key,row,i,p,add(K[:n],g)]+=w*v
    D=clean(D)
    out=defaultdict(blank)
    for (key,row,i,p,H),v in D.items():
        if v.coeffs():
            for (j,z,K),w in rec(i,p,row).items():
                out[key,j*d+z,add(H,K)]+=v*w
    return {k:v for k,v in out.items() if v.coeffs()}




def reduce(source=groups):
    T={((key,p,q),k,K):v for (key,p,q,k,K),v in data(source).items()}
    for level,M in enumerate(systems()):
        T=reduce_once(level,M,T)
    return T
def integrate(source=groups):
    A,B=systems()[1]
    vec=s.Matrix([0,0,-s.Rational(2,3),-s.Rational(1,9),s.Rational(1,3),s.Rational(1,18)])
    assert B*vec==6*vec
    D=horizontal(B,A,[t*vec for t in beta(4,2)],6)
    # Integral with denominators z and z-1, respectively.
    T=[(A.inv()*B*v).col_join(-v) for v in D]
    table=reduce(source)
    rows=defaultdict(lambda:zero)
    for ((key,p,r),j,K),v in table.items():
        assert not K and not v[0] and v.prec>=8
        L=[s.Rational(str(v[i])) for i in range(1,8)]
        a=cmul(L,beta_series((p,1),(r,1)),[z[j] for z in T])
        n=key[0]
        for y in (key,(n,'all'),(0,'total')):
            rows[y]=cadd(rows[y],a)
    norm=cmul(gamma_ratio((-2,),(1,)),[8*(-1)**i for i in range(7)])
    return {k:cmul(v,norm) for k,v in rows.items()}

def save(source=groups,suffix='',count=1324,scope='FFf only, K3q;4. J=[7] includes [5,7], J=[14] includes [12,14]. I=[], J=total gives the sum.'):
    V=integrate(source)
    W=json.loads((results/f'v20jetF13{suffix}_shared.json').read_text(encoding='utf8'))
    U={(t['n'],tuple(t['J']) if isinstance(t['J'],list) else t['J']):[s.sympify(a) for a in t['b']]for t in W}
    def pack(tab):
        out=[]
        for (n,J),row in sorted(tab.items(),key=lambda u:str(u[0])):
            e=[z*(-1)**((5+i)%2) for i,z in enumerate(row)]
            out.append(dict(I=[13]+[15]*(n-1) if n else [],J=J,
                            b=list(map(str,row)),epsilon=list(map(str,e)),
                            numeric=[str(s.N(v,38)) for v in e]))
        return out
    T={k:cadd(U.get(k,zero),V.get(k,zero))for k in set(U)|set(V)}
    data=dict(scope=scope,powers=list(range(-5,2)),records=count,orthogonal=pack(V),overlap=pack(U),combined=pack(T))
    (results/f'v20jetF13{suffix}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data['combined'][0],flush=True)

if __name__=='__main__':
    save()

