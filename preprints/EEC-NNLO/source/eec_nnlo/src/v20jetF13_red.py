"""dlog continuation after adding one Feynman parameter to the full-mass family."""
from v20jetF13 import *
from v20jetF_reduce import s,delta,planes,push,reduce_once,decomp,add
from v20jetF13_ibp import reduce_once

@lru_cache(None)
def systems(seven=False):
    A,B=planes()
    kron=lambda m:s.kronecker_product(s.eye(2),m)
    T=lambda p,q:s.kronecker_product(s.Matrix([[0,0],[p,q]]),s.eye(4))
    U=tuple(map(kron,A))
    H=6*s.eye(8)+T(-1,-2)
    V=list(map(kron,B))
    V[2]+=T(0,8)
    if seven:
        V[0]+=T(-1,-2)
        V[1]+=T(1,-6)
    else:
        V[3]+=T(1,-6)
    W=push(U,(6*s.eye(8)+T(1,-6) if seven else H,H,s.zeros(8))+tuple(V),0)
    return U,W[3:],push(W[3:],W[:3],1)

def first(source=groups,seven=False):
    T=defaultdict(blank)
    for key,J,l,X,D,z in source():
        if min(D[:4])>=0:continue
        n=key[0]
        X,D=oriented((),X,D)
        p,r=-D[0],-D[3]
        i,j,k,m=X
        q0=7-n+i+j+k-J
        y0=7-n+i+j+m
        u0=-3-i-k-2*p
        v0=-3-j-m-2*r
        for (g,A,B,U,V,Z,q,y),w in angular(n,D).items():
            t=int(13 in key[1])
            K=q0+q,y0+y,0,B+m,V,v0+t,-t,A+k,U,u0,Z
            T[(key,2-n+m if seven else 3-n+j),g,K]+=z*b**l*w*(-1)**(K[1]%2)
    T=clean(T)
    print('before A',len(T),flush=True)
    ctx.cap=8
    U=reduce_once(0,planes()[0],T)
    print('after A',len(U),min(v.prec for v in U.values()),flush=True)
    from v20jetF13_simplify import collect
    U=collect(U,7)
    print('simplified A',len(U),flush=True)
    out=defaultdict(blank)
    for ((key,m),g,K),w in U.items():
        for (c,o,t),v in wfactor(m).items():
            y=add(K,(t,o,0,o,t,-o-t,0)if seven else(o,o,0,0,0,-o-t,t))
            out[key,8*(g//4)+4*c+g%4,y]+=w*v*(-1)**(o%2)
    return collect(clean(out),7)

def project(T,level):
    D=defaultdict(blank)
    n=(7,3,0)[level]
    for (key,row,K),v in T.items():
        for (i,p,g),w in decomp(level,K[n:]).items():
            D[key,row,i,p,add(K[:n],g)]+=w*v
    return clean(D)

def save(source=groups,suffix='',seven=False):
    t=time.monotonic()
    T=first(source,seven)
    print('pre B',len(T),flush=True)
    assert seven or all(sum(K[3:])<0 or (sum(K[3:])==0 and row%4==0) for key,row,K in T)
    # The E subsystem containing the polynomial terms has no B-infinity zero mode.
    ix=list(range(0,32,4))
    ix2=[i for i in range(32)if i%4]
    assert all(X.extract(ix,ix2).is_zero_matrix for X in systems(seven)[1])
    assert sum(systems(seven)[1],s.zeros(32)).extract(ix,ix).det()!=0
    T=reduce_once(1,systems(seven)[1],T,seven)
    from v20jetF13_simplify import collect
    T=collect(T,3)
    M=sum(systems(seven)[1],s.zeros(32))
    ker=M.nullspace()
    Z=defaultdict(blank)
    for (key,g,K),v in T.items():
        for j,u in enumerate(ker):
            if u[g%32]:Z[key,K,j]+=v*Q(str(u[g%32]))
    assert not clean(Z)
    print('pre q',len(T),time.monotonic()-t,flush=True)
    T=reduce_once(2,systems(seven)[2],T)
    print('post q',len(T),Counter(min(i for i in range(v.prec)if v[i])for v in T.values()),time.monotonic()-t)
    obj=[[n,J,i,[str(v[k]) for k in range(8)]]for ((n,J),i,K),v in sorted(T.items())]
    (results/f'v20jetF13{suffix}_dlog.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')

if __name__=='__main__':save()
