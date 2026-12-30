"""Reduction of D_R D_S for the opposite spectator on the same detector leg."""
from v20rb7_handoff import *

def pair_lower(h,tab,debug=False):
    keys=sorted({(idx,c)for row in tab.values()for idx,c,b in row})
    zero=lambda:Mat(len(keys),1)
    pair=defaultdict(zero)
    order,res,pol=descend(h,tab,pair)
    assert order==keys
    def single(p,v,u,d,n,k,l,a,s,z):
        for j in range(n+1):
            pol[(p-j,v,u,d),k,l,a,s]+=z*((-1)**j*comb(n,j))
            for y in range(j,n):
                res[('B',p-j,v,u,d,0,n-y),k,l,a,s]+=z*((-1)**j*comb(y,j))
    pure=defaultdict(zero)
    # R^m/D_R = x^-m/D_R - sum_j x^(j-m) R^j.  The two polynomial tails
    # with a pole on the other leg are reduced before the affine weights.
    for ((p,v,u,d,m,n),k,l,a,s),z in pair.items():
        k-=m+n
        for j in range(m):
            single(p,v,d,u,j,k+j,l,a,s,-z)
        for i in range(n):
            single(p,v,u,d,i,k+i,l,a,s,-z)
            for j in range(m):res[('B',p,v,u,d,j,i),k+i+j,l,a,s]+=z
        if u<d:u,d=d,u
        pure[(p,v,u,d),k,l,a,s]+=z
    p0=max(max(t[0][0]for t in pol),max(t[0][0]for t in pure)+1)
    q0=p0-1
    v0=min(min(t[0][1]for t in pol),min(t[0][1]for t in pure)-1)
    d0=min(-5,min(t[0][2]+1 for t in pol),min(t[0][3]+t[0][0]-p0 for t in pol),
           min(t[0][3]+t[0][0]-p0 for t in pure))
    seed=p0,v0,d0-1,d0
    if debug:print('pair',len(pair),len(pure),len(pol),seed,flush=True)
    bucket=defaultdict(lambda:defaultdict(zero))
    for ((p,v,u,d),k,l,a,s),z in pure.items():
        while p<q0:
            k-=1;p+=1
            pol[(p,v,u,d),k,l,a,s]+=z
            pol[(p,v,d,u),k,l,a,s]+=z
            res[('B',p,v,u,d,0,0),k,l,a,s]-=z
            z=-z;l+=1
        bucket[u+d-2*d0][(p,v,u,d),k,l,a,s]+=z
    pure=defaultdict(zero)
    # The w IBP is performed before the nu shift. Its lower poles use nu-1.
    for r in range(max(bucket),-1,-1):
        for ((p,v,u,d),k,l,a,s),z in bucket.pop(r).items():
            if not r:
                assert u==d==d0
                pure[p,v,k,l,a,s]+=z
                continue
            if u<d:u,d=d,u
            u-=1
            c=z/(2*h+u+d)
            bucket[r-1][(p,v,u,d),k,l,a,s]+=c*(h+u)
            w=c*(4*h+v)
            pol[(p,v-1,u+1,d+1),k-1,l,a,s]+=w
            pol[(p,v-1,d+1,u+1),k-1,l,a,s]-=w
    for (p,v,k,l,a,s),z in pure.items():
        while v>v0:
            k-=1;v-=1
            pol[(p,v,d0,d0+1),k,l,a,s]-=2*z
        assert p==q0
        res[('T',2),k,l,a,s]+=z
    # The shift in P of the nu-remainder can require a smaller d0; its
    # dangerous terms have p offsets tied to the original lower bound.
    assert all(t[0][2]>=d0-1 and t[0][3]+t[0][0]-p0>=d0 for t in pol)
    canonical(h,pol,res,seed)
    return keys,res,seed

if __name__=='__main__':
    T=inputs((296,))
    h=C('1.043').mid()
    ctx.prec=230
    t=time.monotonic()
    table=compile2(T)
    print('compiled',len(table),time.monotonic()-t,flush=True)
    keys,res,seed=pair_lower(h,table,True)
    print('lower',len(res),seed,time.monotonic()-t,flush=True)


