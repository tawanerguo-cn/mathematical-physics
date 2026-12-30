"""Algebra for id 281 with both detector edges on spectator 2."""
from v20rb9 import *
from v20rb9_448 import pr,hh,xx,cg,al0,pp,LL,Z,one,mult_pos,clean
from v20rb9_one import lift1

@lru_cache(None)
def extra281(A,D):
    # d,z are inactive; a,y are the two active edges after multiplication by w.
    n=-A[1];r=-D[1]
    assert min(n,r)>=0
    K=(V-X)*d+(U-X)*z+(a*z+d*y)*(1-X*J)+d*z*(1-X*J+X*J*Tw)
    ans=[]
    for t in range(max(n,r),n+r+1):
        f=Q(factorial(n)*factorial(r)*(-1)**(t+n+r),factorial(t))
        for m,v in (K**t).terms():
            if (m[1],m[3])!=(n,r):continue
            i,j,b,c,l,h,W=map(int,(m[0],m[2],*m[4:8],m[9]))
            u=mult(A[0],i)*mult(D[0],j)
            if u:ans.append((t,A[0]+i,D[0]+j,b,c,l,h,W,u*f*v))
    return ans

@lru_cache(None)
def poly0(c,n,hp,x,u,al,s,inv):
    return cg**c*(hh-1)**n*hh**hp*xx**(x+u)*al0**(al-u+2)*(1-al0)**inv*pp**s

def source281(T):
    V0=defaultdict(Q)
    for idx,e,tr in T:
        for c,n,m,r,q in tr:
            for k,o,v in trace_blocks(e,m):V0[k,o,c,n]+=v*Q(r,q)
    W=defaultdict(Z)
    simple=defaultdict(Z)
    for (k,o,c,n),v in V0.items():
        if not v:continue
        p,g,A,D,w,U0,r,s,l,e,f=k
        f0,u,al,s0,inv,hi=o
        if A[0]<=0 or D[0]<=0:
            if D[0]>0:k=(p,g,D,A,w,U0,s,r,l,f,e)
            for (wt,m,p0,x,b),u0 in lift1(k):
                wp,o1,k1,w1,w2=wt
                z=poly0(c,n,hi,x+f0,u,al,s0,inv)*mult_pos(1,o1,k1)
                simple[m,p0,b,wp,w1,w2]+=v*u0*z
            continue
        for t,i,j,b,c0,G,z,y,m in extra281(A,D):
            for r0 in range(1-l):
                key=(p+t+r0,g+G-l+r0,i+r0,j+r0,e+b,f+c0,w-r0,U0-y+r0)
                z0=poly0(c,n,hi,z+r0+f0,u,al,s0,inv)*mult_pos(1,g+G+r0,-l-r0)
                W[key]+=z0*(v*m*comb(-l,r0)*mult(i,r0)*mult(j,r0)*(-1)**r0)
    return clean(W),clean(simple)

def powered281(W):
    top=max(i+j-2 for p,H,i,j,a,b,w,r in W)
    active=[defaultdict(Z)for _ in range(top+1)]
    for k,v in W.items():
        d=k[2]+k[3]-2
        active[d][k]+=v*xx**(top-d)
    edge=defaultdict(Z);boundary=defaultdict(Z)
    for n in range(top,0,-1):
        for (p,H,i,j,a,b,w,r),Y in list(active[n].items()):
            if not Y:continue
            if i<j:i,j,a,b=j,i,b,a
            assert i>1 and j>0
            Y=Y*Q(1,i-1)
            # a K^-P= [S w/W (d_v-d_y)-w^2 d_w] K^(1-P) /[(P-1)x].
            q=i-1
            active[n-1][p-1,H,q,j,a,b,w+1,r]+=Y*(2*hh+w+r)
            if H!=r:active[n-1][p-1,H,q,j,a,b,w+1,r-1]+=Y*(H-r)
            if b:active[n-1][p-1,H-1,q,j,a,b-1,w+1,r-1]-=Y*b
            if j==1:edge[p-1,H-1,q,a,b,w+1,r-1]+=Y*xx**(n-1)
            else:active[n-2][p-1,H-1,q,j-1,a,b,w+1,r-1]+=Y*xx
            boundary[p-1,H-1,q,j,a,w+1,r-1]-=Y*xx**(n-1)
        active[n].clear()
    return top,clean(active[0]),clean(edge),clean(boundary)

if __name__=='__main__':
    t=monotonic()
    W,D0=source281(data((281,)))
    print('raw',len(W),len(D0),sum(len(x)for x in W.values()),monotonic()-t,flush=True)
    top,T,E,H=powered281(W)
    print('post',top,[(len(v),sum(len(x)for x in v.values()))for v in (T,E,H)],monotonic()-t,flush=True)
    for name,Y in [('bulk',T),('edge',E),('boundary',H)]:
        print(name,len(Y),[(min(j),max(j))for j in zip(*Y)],monotonic()-t,flush=True)
    print('B-H',Counter(k[-1]-k[1]for k in T))
    print('UV',Counter((k[4],k[5])for k in T))
