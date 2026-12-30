"""Collapse the divided difference to one master; the ordinary faces are 7+12 and 7+13."""
from v20rb14_s12 import *

def compile12(T,verbose=True,raw=False,rows=None):
    ctx.prec=max(ctx.prec,820)
    st=time.monotonic()
    (tag,off,j0,p0,p,S,_),G,V,Z,Y=source12(T,verbose,rows)
    den=H(2,p0+1,p-p0)
    dlo=min(-1,min(d for b,d in Y))
    d1=max(-1,max(d for b,d in Y))
    b1=max(b for b,d in Y)
    assert min(b for b,d in Y)>=0
    def dy(d,u):return H(1,p-u+1,u-d)*l**(u-d)
    def ry(b,m):return H(3,p+S-m+1,m-b)
    def up(d,u):return H(1,d,u-d)
    pref=den*dy(-1,d1)*ry(0,b1)*up(dlo,-1)
    def strech(table):return defaultdict(zero,{q:v*pref for q,v in table.items()})
    G,V,Z=map(strech,(G,V,Z))
    Y=defaultdict(zero,{(b,d):v*dy(max(-1,d),d1)*ry(b,b1)*up(dlo,min(-1,d)) for (b,d),v in Y.items()})
    def face(n,b,d,v):
        a=S-b
        assert b>d
        for i in range(b-d):
            G[p+1,n,a+i,d]+=v*((-1)**i*comb(b-d-1,i))
        V[p+1,p+1,n,a,b,d+p+2]-=v
    def difference(b,d,v):
        face(1,b,d+1,v*l)
        face(2,b,d+1,v*l*l)
        face(2,b+1,d+1,v*xx*l)
        V[p+1,p+1,1,S-b,b,d+p+2]-=v*(2*l)
        V[p+1,p+1,1,S-b,b,d+p+1]+=v
        V[p+1,p+1,1,S-b,b,d+p+3]+=v*l
    # y(1-Ly) d/dy, keeping D1=K1^-P-K2^-P together at y=1
    for d in range(dlo,-1):
        for q in list(Y):
            if q[1]!=d:continue
            b=q[0];u=Y.pop(q)
            Y[b,d+1]-=u*l*(h+p-d)
            difference(b,d,u*up(d+1,-1)*ry(0,b))
    for d in range(d1-1,-2,-1):
        for q in list(Y):
            if q[1]!=d+1:continue
            b=q[0];u=Y.pop(q)
            Y[b,d]-=u*(h+d)
            v=u*dy(-1,d)*ry(0,b)
            difference(b,d,v)
    for b in range(b1-1,-1,-1):
        u=Y.pop((b+1,-1),zero())
        Y[b,-1]+=u*(h+b-eta-p)
        v=u*ry(0,b)
        for j in (b,b+1):
            # Keep the total (1+r) power fixed in the r* derivative.
            face(1,j,-1,v)
            face(2,j,-1,v*l)
            V[p+1,p+1,1,S-j,j,p+1]+=v
            V[p+1,p+1,1,S-j,j,p]-=v
    assert set(Y)=={(0,-1)}
    G,V,Z,Y=map(clean,(G,V,Z,Y))
    if verbose:print('faces',len(G),len(V),len(Z),len(Y),time.monotonic()-st,flush=True)
    # Regular 7+13 block. It has no extra boundary source.
    meta=(p0,p,S,(dlo,d1),b1,off,j0-d1-1)
    if raw:return meta,V
    reg=regular((tag,None,meta,V,{},{}),verbose)
    spec,pref,F,B0=reg
    q,R=line(reg,{},verbose)
    if verbose:print('reduced',spec,pref,q,time.monotonic()-st,flush=True)
    if rows is not None:
        bmin=min(t[3]for t in G)
        D=defaultdict(zero)
        for t,u in G.items():
            k,n,a,b=t[:4]
            i=t[4] if len(t)>4 else 0
            for j in range(b-bmin+1):
                D[k,n,a+j,bmin,i,a+b]+=u*(comb(b-bmin,j)*(-1)**j)
        G=clean(D)
    return (tag,meta,spec,pref,q,encoded(G),encoded(Z),encoded(Y),encoded(F),encoded(R))

def scale12(h,meta):
    p0,p,S,(dlo,d1),b1,off,j0=meta
    return 1/(mult(2*h+1+p0,p-p0)**2*mult(h+p-d1+1,d1+1)*mult(3*h+p+S-b1+1,b1)*mult(h+dlo,-1-dlo))

if __name__=='__main__':
    import sys
    compile12(data_extra(tuple(map(int,sys.argv[1:]))or(585,)))

