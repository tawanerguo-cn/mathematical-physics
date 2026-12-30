"""012 x 023 angular projection. u carries a shifted propagator from v/u."""
from v20jetind import leg,Q,Poly,series,results,colors,lru_cache,Counter,defaultdict
from itertools import product
def read():
    T={tuple(J):P for I,J,P in series() if I==[7,13]}
    assert len(T)==4 and sum(map(len,T.values()))==4906
    return T
def tensor(D):
    a,l,e,m,k=D
    if m==0:return [(-a-l-k,e,l,k,Q(1))]
    assert m==1
    z=Counter()
    z[0,0,0,0]=Q(1);z[1,0,1,0]=Q(1)
    for x,y,s in [(0,0,1),(1,0,1),(0,1,-1)]:
        for v,w,t in [(0,0,1),(1,0,1),(0,1,-1)]:z[x,y,v,w]-=Q(s*t,2)
    return [(-a-l-k-x,e+y,l+v,k+w,p)for (x,y,v,w),p in z.items()if p]

b=Poly([0,1]);den=1-b
@lru_cache(None)
def primary(m,e):
    # (component Z,U,V,L; t, Y, R, t+R, Y+R; coefficient) times (1-b)
    if e==0:
        if m==0:return [(1,1,0,0,-1,0,den)]
        if m==1:return [(2,1,1,-1,0,0,den)]
        assert m==2
        return [(2,1,2,-2,1,0,4*b-1),(2,1,3,-1,0,0,2-8*b),(1,1,2,-2,1,0,3*b)]
    if e<0:
        assert e==-1
        if m==0:return [(i,0,1,0,0,-1,den)for i in (1,3)]
        assert m==1
        return [(0,0,1,-1,0,0,den),(2,0,2,-1,0,0,-den)]+[(i,0,2,-1,0,-1,-den)for i in (1,3)]
    assert e==1 and m in (1,2)
    return [(i,t+1,y,r-1,u,v,-p)for i,t,y,r,u,v,p in primary(m-1,0)]+[(i,t+1,y-1,r,u,v,-p)for i,t,y,r,u,v,p in primary(m,0)]

@lru_cache(None)
def expand(J,X,D):
    a,r,y,s=X
    out=defaultdict(Poly)
    for m,e,l,k,p in tensor(D):
        for (i,t,u,A,F,G,w),(rev,v,z,C,H,L,f) in product(primary(m,e),leg(l,k)):
            # S angular factor type is P for rev=0; adjoin it to the G_Y system
            # unless explicitly using G_t. v20jetind.leg calls the detector x=t.
            key=(a+t+v+1,y+u+z,r+A+2,-J.count(7),F,G,s+C+1,H-J.count(13),L,-5)
            out[rev<0,2*i+abs(rev),key]+=p*w*f
    return {k:v for k,v in out.items()if v}

def angular(T):
    out=defaultdict(Poly)
    for J,P in T.items():
        for c,k,X,D,p,q in P:
            wt=Poly([0]*k+[Q(p,q)])
            for (opp,i,key),z in expand(J,tuple(X),tuple(D)).items():out[opp,(J,c),i,key]+=wt*z
    return {k:v for k,v in out.items() if v}
if __name__=='__main__':
    T=read();M=angular(T)
    print(len(M),Counter((o,i)for o,c,i,key in M))
    print([(min(k),max(k))for k in zip(*(key for o,c,i,key in M))])
