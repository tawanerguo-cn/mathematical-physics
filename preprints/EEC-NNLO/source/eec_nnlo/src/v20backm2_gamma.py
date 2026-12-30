"""Gamma residues with a common rapidity shift eta=t*b."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(880)
    assert guard.keep
from v20backm2_factor import *
from v20backrad_two import H,coeff
from v20backbeta import beta_chain,Ctx
from v20backgamma import matrix


@lru_cache(100000)
def regular(N,D,power=4):
    # Signed gamma product, omitting exp(-gamma_E*linear).
    q=Q(1);g=Q(0);dg=Q(0);f=[];offset=0
    for t,L in ((1,N),(-1,D)):
        for m,a,u in L:
            c=coeff(m)
            h=H(m-1 if m>0 else -m)
            g+=a*t*h;dg+=u*t*h
            q=q*c if t==1 else q/c
            if m>0:continue
            power-=t
            if not a:
                if not u:
                    if t==-1:return P([])
                    raise ValueError(('zero argument',m,N,D))
                offset+=t
                q=q/u if t==1 else q*u
            else:
                q=q/a if t==1 else q*a
                if u:f.append((t,Q(u,a)))
    if offset<0 or power>1:return P([])
    assert power>=0,(power,N,D)
    v=[q]+[Q(0)]*offset
    for t,r in f:
        for k in (range(1,offset+1) if t==1 else range(offset,0,-1)):v[k]-=t*r*v[k-1]
    return jet(P([v[-1],v[-1]*g+(v[-2]*dg if offset else 0)])*b**power)


@cache
def projected(n,S,A,with_r=False):
    m=n-1+int(with_r)
    R=Ctx.get(tuple('t'+str(j)for j in range(m)))
    q=list(R.gens());B=q[:n-1];B.insert(S[0],R.constant(1))
    H0=sum(B[j]for j in S)
    F0=0
    if with_r:
        r=q[-1];s=1+r
        u=min(y[6] for i,j,y in A)
        p=min(y[7] for i,j,y in A)
    else:u=p=0
    for i,j,y in A:
        assert not any(y[:6]+y[8:])
        if with_r:F0+=B[i]*B[j]*r**(y[6]-u)*s**(y[7]-p)
        else:
            assert not any(y)
            F0+=B[i]*B[j]
    factors=[H0,F0]+([s]if with_r else [])
    ans=beta_chain(factors)
    if not ans:return None
    width,table=ans
    mat,sgn=matrix(*ans)
    assert width==1
    return tuple(tuple(map(int,row))for row in mat.tolist()),sgn,u,p


@cache
def loop(n,S,A,nu,l,R=None):
    # H^(2L-N-sum(nu)-2b) F^(-L+b) on gamma_s0=1.
    M=projected(n,S,A,R is not None)
    if M is None:return None
    V,sign,u,p=M
    values=[(1+nu[i],0,0)for i in range(n)if i!=S[0]]
    if R is not None:
        y0,y1,z0,z1=R
        values.append((y0-u*l,y1+u,1))
    values.extend([(2*l-n-sum(nu),-2,0),(-l,1,0)])
    if R is not None:values.append((z0-p*l,z1+p,0))
    N=[(l,-1,0)];D=[]
    for row,t in zip(V,sign):
        pair=tuple(sum(h*r for h,r in zip(row,y))for y in zip(*values))
        (N if t==1 else D).append(pair)
    return tuple(N),tuple(D)


def inspect(u):
    if u<0:
        u=-1-u
        count=Counter();tags=[];indices={}
        for e,M,R in getlines('RV'):
            for a0,ext,H,axis,U,S,B,D in plans(e,tuple(M)):
                if axis!=u:continue
                item=(len(H),S,labels(u,B))
                count[indices.setdefault(item,len(indices))]+=1
        tags=list(indices)
    else:
        tags,rows=head(u)
        count=Counter(w[0]for w in rows)
    stat=Counter()
    for k,G in enumerate(tags):
        if not count[k]:continue
        T,V=split(*G)
        n,S,_=G
        t=[(i,j,name(v))for i,j,v in V if any(v)]
        if any(any(v[:6]+v[8:])for i,j,v in V):mark='X'
        elif projected(n,S,V,bool(t)):mark='R'if t else'B'
        else:mark='F'
        print(k,mark,count[k],n,S,name(T[-1]),t,flush=True)
        stat[mark]+=count[k]
    print('total',u,stat)


if __name__=='__main__':
    import sys
    for u in map(int,sys.argv[1:]):inspect(u)
