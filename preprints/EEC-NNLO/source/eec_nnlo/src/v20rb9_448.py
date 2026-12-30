"""Id 448 algebraic reduction. Normalize every powered integral by (eta)_p."""
from v20rb9_439 import extra
from v20rb9_one import lift1
from v20rb9 import *
pr=Ring.get(('h','x','color','alpha','power'))
hh,xx,cg,al0,pp=pr.gens()
LL=1-xx
one=pr.constant(1)
Z=lambda:pr.constant(0)

@lru_cache(None)
def mult_pos(a,b,n):
    return prod((a*hh+b+j for j in range(n)),start=one)

def scaled(h):return (h-1)**2*mult(2*h,6)

@lru_cache(None)
def factor(w,W,g,k,idx,b,hi,x,u,a,s,inv):
    assert min(w,W)>=-1 and w+W<=6
    f=mult_pos(1,-1,w+1)*mult_pos(1,-1,W+1)*mult_pos(2,w+W,6-w-W)
    f*=mult_pos(1,g,k)*cg**idx*(hh-1)**b*hh**hi
    f*=xx**(x+u)*al0**(a-u+2)*(1-al0)**inv*pp**s
    return f

def source448(T):
    V0=defaultdict(Q)
    for idx,e,tr in T:
        for c,n,m,r,q in tr:
            for k,o,v in trace_blocks(e,m):V0[k,o,c,n]+=v*Q(r,q)
    W=defaultdict(Z)
    simple=defaultdict(Z)
    active=0
    for (k,o,c,n),v in V0.items():
        if not v:continue
        p,g,A,D,w,U0,r,s,l,e,f=k
        f0,u,al,s0,inv,hi=o
        if A[0]<=0 or D[1]<=0:
            if D[1]>0:
                k=(p,g,D[::-1],A[::-1],U0,w,s,r,l,f,e)
            for (wt,m,p0,x,b),u0 in lift1(k):
                wp,o1,k1,w1,w2=wt
                z=factor(w1,w2,o1,k1,c,n,hi,x+f0,u,al,s0,inv)
                simple[m,p0,b,wp]+=v*u0*z
            continue
        for t,i,j,b,c0,G,z,d,y,m in extra(A,D):
            for r0 in range(1-l):
                key=(p+t+r0,g+G-l+r0,i+r0,j+r0,e+b,f+c0)
                z0=factor(w-d,U0-y,g+G+r0,-l-r0,c,n,hi,z+r0+f0,u,al,s0,inv)
                W[key]+=z0*(v*m*comb(-l,r0)*mult(i,r0)*mult(j,r0))
                active+=1
    return {k:v for k,v in W.items()if v},{k:v for k,v in simple.items()if v}

def powered(W):
    top=max(i+j-2 for p,H,i,j,a,b in W)
    active=[defaultdict(Z)for _ in range(top+1)]
    for k,v in W.items():
        d=k[2]+k[3]-2
        active[d][k]+=v*(xx*LL)**(top-d)
    edge=defaultdict(Z);gauss=defaultdict(Z)
    for n in range(top,0,-1):
        for (p,H,i,j,a,b),Y in list(active[n].items()):
            if not Y:continue
            if i<j:i,j,a,b=j,i,b,a
            assert i>1 and j>0
            Y=Y*Q(1,i-1)
            # Remaining integration weights a^(i-2) z^(j-1) U^a V^b S^(-H).
            def put(dp,dk,u,v,A,B,r):
                if u==0 or v==0:
                    if u==0:u,v,A,B=v,u,B,A
                    edge[p+dp,H+dk,u,A,B]+=Y*r*(xx*LL)**(n-1)
                else:
                    m=u+v-2
                    active[m][p+dp,H+dk,u,v,A,B]+=Y*r*(xx*LL)**(n-1-m)
            q=i-1
            put(-1,0,q,j,a,b,xx*(hh+1+p-H))
            put(-1,-1,q,j,a,b,hh+H-3-a-b)
            if a:put(-1,-1,q,j,a-1,b,xx*a)
            if b:put(-1,-1,q,j,a,b-1,b)
            put(0,0,q,j,a+1,b+1,-xx)
            put(0,-1,q,j,a,b,xx**2)
            put(-1,-1,q,j-1,a,b+1,one)
            put(-1,-1,q,j-1,a,b,-one)
            put(-1,-1,q-1,j,a+1,b,one)
            put(-1,-1,q-1,j,a,b,-xx)
            gauss[p-1,H,q,j,b]-=Y*LL*(xx*LL)**(n-1)
        active[n].clear()
    clean=lambda W:{k:y for k,y in W.items()if y}
    return top,clean(active[0]),clean(edge),clean(gauss)

def clean(W):return {k:v for k,v in W.items()if v}
@lru_cache(None)
def sym_uv(i,j):
    # S=U+V-1, T=uv. UV=S+T.
    if i>j:return sym_uv(j,i)
    if i:return (S0+C0)**i*sym_uv(0,j-i)
    if j==0:return ring.constant(1)
    if j==1:return (1+S0)*Q(1,2)
    return (1+S0)*sym_uv(0,j-1)-(S0+C0)*sym_uv(0,j-2)

def bulk_terms(T):
    W=defaultdict(Z)
    for (p,H,i,j,a,b),v in T.items():
        assert i==j==1
        for n,f in sym_uv(a,b).terms():
            s,t=map(int,n[-2:])
            W[p,H-s,t]+=f*v
    return clean(W)
def edge_terms(E):
    # U=S+L-A, V=x+A. First remove U and then V.
    W=defaultdict(Z)
    for (p,H,d,a,b),v in E.items():
        for j in range(b+1):
            W[p-d,H,d-j,a]+=comb(b,j)*xx**(b-j)*v
    C=defaultdict(Z)
    for (p,H,d,a),v in clean(W).items():
        for j in range(a+1):
            for r in range(a-j+1):
                C[p,H-j,d-r]+=comb(a,j)*comb(a-j,r)*(-1)**r*LL**(a-j-r)*v
    return clean(C)

def compile448(rows):
    W,B0=source448(rows)
    top,T,E,H=powered(W)
    B1=bulk_terms(T)
    E1=edge_terms(E)
    return top,B0,B1,E1,H

if __name__=='__main__':
    t=monotonic()
    W,B0=source448(data((448,)))
    print('raw',len(W),len(B0),sum(len(x)for x in W.values()),monotonic()-t,flush=True)
    top,T,E,H=powered(W)
    print('post',top,[(len(v),sum(len(x)for x in v.values()))for v in (T,E,H)],monotonic()-t,flush=True)
    for name,Y in [('bulk',bulk_terms(T)),('edge',edge_terms(E)),('gauss',H)]:
        print(name,len(Y),sum(len(x)for x in Y.values()),[(min(j),max(j))for j in zip(*Y)],monotonic()-t,flush=True)
