"""Sequential dlog reduction in R,S,t for the 012,023 term."""
import sympy as s
from flint import fmpq_mat as Mat, fmpq_series as Rat,ctx
import json,time
from v20jetmix import read,angular,Q,results,defaultdict,lru_cache,Counter
cap=7
ctx.cap=max(ctx.cap,cap)

def delta0(mode,i,j):
    if i>j:
        c,k=delta0(mode,j,i)
        return -c,k
    if mode==0:
        # roots 0,-1,-t,t-1,-1-S. outputs t,t-1,S,S+1,S+t,S+1-t
        return {(0,1):(1,(0,0,0,0,0,0)),(0,2):(1,(1,0,0,0,0,0)),
                (0,3):(-1,(0,1,0,0,0,0)),(0,4):(1,(0,0,0,1,0,0)),
                (1,2):(1,(0,1,0,0,0,0)),(1,3):(-1,(1,0,0,0,0,0)),
                (1,4):(1,(0,0,1,0,0,0)),(2,3):(-2,(0,0,0,0,0,0,1)),
                (2,4):(1,(0,0,0,0,0,1)),(3,4):(1,(0,0,0,0,1,0))}[i,j]
    if mode==1:
        return {(0,1):(1,(0,0,0)),(0,2):(1,(1,0,0)),(0,3):(-1,(0,1,0)),
                (1,2):(1,(0,1,0)),(1,3):(-1,(1,0,0)),(2,3):(-2,(0,0,1))}[i,j]
    return (Q(0),Q(1),Q(1,2))[i]-(Q(0),Q(1),Q(1,2))[j],()

def delta(mode,i,j):
    c,k=delta0(mode,i,j)
    if mode==0:
        if len(k)==6:k=k+(0,)
        k=k[:2]+k[-1:]+k[2:-1]
    return c,k

def push(U,H,mode):
    n=len(U);d=U[0].rows
    W=[s.diag(*([x]*n)) for x in H]
    for i in range(n):
        for j in range(n):
            if i==j:continue
            for k,p in enumerate(delta(mode,i,j)[1][:len(H)]):
                if p:
                    W[k][d*i:d*(i+1),d*i:d*(i+1)]+=U[j]*p
                    W[k][d*i:d*(i+1),d*j:d*(j+1)]-=U[j]*p
    return tuple(W)

def first():
    # log(t),log(Y),log(R),log(1+R),log(t+R),log(Y+R)
    mats=[s.zeros(4)for _ in range(6)]
    Z,U,V,L=s.eye(4).tolist()
    def add(i,coeff,row):
        for m,c in zip(mats,coeff):
            if c:
                for j,p in enumerate(row):m[i,j]+=c*p
    dz=(0,1,1,0,-1,0)
    dc=(1,0,0,1,-1,0)
    mul=(0,-2,2,0,-2,0)
    h=s.S.Half
    add(1,mul,U);add(2,mul,V)
    add(1,dz,[0,h,h,0]);add(2,dz,[0,-3*h,-3*h,0])
    for i in (1,2):add(i,dc,[0,3*h,-h,0])
    add(3,(0,-3,1,0,0,2),[0,1,0,1])
    add(3,(0,-1,1,0,0,0),[-1,0,1,0])
    add(3,(-3,0,-1,0,4,0),U)
    add(3,(1,0,-1,0,0,0),V)
    return mats

@lru_cache(None)
def systems(opp):
    V=s.Matrix([[1,0],[1,0]]);W=s.Matrix([[1,0],[-1,0]]);D=s.diag(0,2)
    I=s.eye(8)
    R=lambda A:s.kronecker_product(A,s.eye(2))
    S=lambda A:s.kronecker_product(s.eye(4),A)
    t,y,a,u,p,q=map(R,first())
    U=(a+2*I,u,p,q,-8*I)
    H=[2*I+t+S(W if opp else V),2*I+y+S(V if opp else W),s.zeros(8),S(V),S(W)]
    H+=[S(D),s.zeros(8)] if opp else [s.zeros(8),S(D)]
    YY=push(U,H,0)
    X=push(YY[3:],YY[:3],1)
    return U,YY[3:],X

def shift(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,m):return tuple(i*m for i in a)
@lru_cache(None)
def apart(mode,t):
    m=[i for i,n in enumerate(t) if n<0]
    p=[i for i,n in enumerate(t) if n>0]
    if len(m)+len(p)<=1 and (not p or p[0]==0):
        i=m[0]if m else 0
        return {(i,t[i],(0,)*(7,3,0)[mode]):Q(1)}
    res=defaultdict(Q)
    def add(T,c=1,u=None):
        for (i,n,z),v in apart(mode,tuple(T)).items():
            res[i,n,z if u is None else shift(z,u)]+=v*c
    if len(m)>=2:
        i,j=m[:2];w=list(t)
        c,u=delta(mode,i,j);w[j]+=1
        add(w,Q(1)/c,scale(u,-1))
        w[i]+=1;w[j]-=1
        add(w,-Q(1)/c,scale(u,-1))
    else:
        i=m[0]if m else 0;j=next(j for j in p if j!=i)
        c,u=delta(mode,i,j)
        w=list(t);w[j]-=1;add(w,c,u)
        w[i]+=1;add(w)
    return {k:w for k,w in res.items()if w}

def reduce_step(mode,Sys,T,opp,point=None):
    d=Sys[0].rows
    M=[Mat([[Q(str(z))for z in row]for row in m.tolist()])for m in Sys]
    def blank():return Rat([],prec=cap)if point is None else Q(0)
    def active(x):return bool(x.coeffs())if point is None else bool(x)
    one=Rat([1],prec=cap)if point is None else Q(1)
    @lru_cache(None)
    def matrix(i,n):
        W=M[i] if n<0 else sum(M,Mat(d,d))
        out=defaultdict(list)
        if point is not None:
            I=Mat([[int(a==c)for c in range(d)]for a in range(d)])
            B=(I*(n+1)+W*point).inv()*(-point)
        for j,E in enumerate(M):
            if i==j:continue
            if point is not None:
                Z=B*E
                for a in range(d):
                    for c in range(d):
                        if Z[a,c]:out[a].append((j,c,Z[a,c]))
                continue
            Z=E*Q(-1,n+1)
            terms=[Z]
            if mode==2 and not opp:
                D=Mat([[int(j==1 and m==l)for l in range(d)]for m in range(d)])*Q(-1,n+1)
                dots=[D]
            for _ in range(cap-2):
                if mode==2 and not opp:
                    D=(W*D+(Z if i==1 or n>=0 else Mat(d,d)))*Q(-1,n+1)
                    dots.append(D)
                Z=(W*Z)*Q(-1,n+1);terms.append(Z)
            for a in range(d):
                for c in range(d):
                    v=[w[a,c] for w in terms]
                    if any(v):out[a].append((j,c,Rat([0]+v,prec=cap)))
                    if mode==2 and not opp:
                        g=[w[a,c] for w in dots]
                        if any(g):out[a+d].append((j,c,Rat([0]+g,prec=cap)))
        return out

    @lru_cache(None)
    def rec(i,n,z):
        if n==-1:return {(i,z,(0,)*(7,3,0)[mode]):one}
        out=defaultdict(blank)
        for j,w,coef in matrix(i,n)[z]:
            P=[0]*len(M);P[i]=n+1;P[j]-=1
            for (h,p,e),r in apart(mode,tuple(P)).items():
                if (h,p)==(i,n):
                    assert n>=0 and r==1 and not any(e)
                    continue
                for (u,v,b),y in rec(h,p,w).items():out[u,v,shift(e,b)]+=coef*r*y
        return {k:v for k,v in out.items()if active(v)}

    @lru_cache(None)
    def diff(i,n,z):
        if n==-1:return {}
        out=defaultdict(blank)
        for m,fn in ((z+d,rec),(z,diff)):
            for j,w,coef in matrix(i,n)[m]:
                P=[0]*len(M);P[i]=n+1;P[j]-=1
                for (h,p,e),r in apart(mode,tuple(P)).items():
                    if (h,p)==(i,n):continue
                    for (u,v,b),y in fn(h,p,w).items():
                        if u==1:out[u,v,shift(e,b)]+=coef*r*y
        return {k:v for k,v in out.items()if active(v)}
    reduced=defaultdict(blank)
    for (idx,z,K),value in T.items():
        if mode==0:
            t,y,r,B,C,D,a,b,c,w=K
            power=(r,B,C,D,w)
            other=(t,y,0,a,b,c if opp else 0,0 if opp else c)
            if y%2:value=-value
        elif mode==1:
            t,y,z0,*p=K
            power=tuple(p[:len(M)])
            assert not any(p[len(M):])
            other=(t,y,z0)
        else:
            assert len(K)==3 and not any(K[len(M):])
            power=tuple(K[:len(M)])
            other=()
        for (i,n,H),u in apart(mode,power).items():
            reduced[idx,z,i,n,shift(other,H)]+=value*u
    out=defaultdict(blank)
    for (idx,z,i,n,H),v in reduced.items():
        if active(v):
            for (j,w,K),l in rec(i,n,z).items():out[idx,j*d+w,shift(H,K)]+=v*l
            if mode==2 and point is None and not opp:
                for (j,w,K),l in diff(i,n,z).items():out[idx,3*d+w,shift(H,K)]+=v*l
    diff.cache_clear();rec.cache_clear();matrix.cache_clear()
    return {k:v for k,v in out.items()if active(v)}

def reduce_all(tab,point=None,verbose=False):
    ans={};t=time.time()
    for opp in (True,False):
        T={(idx,z,K):(Rat(v.coeffs(),prec=cap)if point is None else v(point))for (o,idx,z,K),v in tab.items()if opp==o}
        for mode,L in enumerate(systems(opp)):
            T=reduce_step(mode,L,T,opp,point)
            if verbose:print(opp,mode,len(T),len(L),round(time.time()-t,2),flush=True)
        for ((J,c),k,E),v in T.items():
            assert not E
            ans[opp,J,c,k]=v
    return ans

def run():
    A=reduce_all(angular(read()),verbose=True)
    print(Counter((o,k//systems(o)[2][0].rows)for (o,J,c,k)in A))
    rows=[(o,J,c,k,list(map(str,v.coeffs())))for (o,J,c,k),v in sorted(A.items())]
    (results/'v20jetmix_rows.json').write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
