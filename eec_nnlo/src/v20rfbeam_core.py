"""All integer shifts for the 02-12 angular pair on the four-particle RR ray.

Here 'order' denotes the angular power N in z**(N-1+3*b), not the order in b.
The input coefficients have the v20jet4 convention, and b=-epsilon.
"""
import gzip,json,time
from math import comb
from functools import lru_cache as cache
from collections import defaultdict,Counter
from v20rfbeam_source import source as sources
from v20rfour import degree,results,Q
import v20jbeam as jb
import v20jbeam3 as j3
import v20jbeam3_exact as ex
import v20jbeam_color2 as j2
import v20jbeam_move as jm
from v20jbeam import one,b,h,clean,zero,rising,shift
from itertools import product
from v20jetone_exact import mult
from v20input import colors

P2=(0,2)
P3=(0,2,3)
PM=(0,1,2)
def display(key):
    idx,I,J,p,c=key
    return f"{idx}_{''.join(map(str,p))}_{c}"

def swap(X,D):
    return (X[1],X[0],X[2],X[3]),(D[2],D[3],D[0],D[1],D[4])

@cache(None)
def factor(k,n,tri):
    # b Gamma(m-1-b)/Gamma(1-b) with m=k-n (02);
    # b Gamma(m+1-b)/Gamma(1-b) after the third edge is combined.
    j=k-n+(1 if tri else -1)
    v=-one
    if j>0:v=b*rising(1-b,j-1)
    elif j<0:v=(-1)**(-j+1)/rising(h,-j)
    assert k in (1,2)
    return v*rising(h,n)/h

@cache(None)
def gaussian(labels,tri):
    """Expand radial powers and angular pairings, collecting c^l, x,y,r,D,E,S.
    For two-edge input the radial variable is measured in units S/s.
    """
    coords=j3.coord if tri else lambda j:[jb.V(j)]
    out=defaultdict(zero)
    def recurse(rem,n,pairs,polys):
        if not rem:
            for l,t in j3.product_c(*polys).items():
                for e,v in t.items():
                    ee=(*e[:5],e[5]+(0 if tri else n))
                    out[n,l,ee]+=v/rising(h,pairs)
            return
        i,*rest=rem
        recurse(rest,n+1,pairs,polys)
        recurse(rest,n,pairs,polys+[coords(i)])
        for t,j in enumerate(rest):
            dot=[jb.plus(u,v,jb.times(jb.term(-1),jb.dist(i,j)) if k==0 else {})
                 for k,(u,v)in enumerate(zip(coords(i),coords(j)))]
            recurse(rest[:t]+rest[t+1:],n+1,pairs+1,polys+[dot])
    recurse(labels,0,0,[])
    return tuple((n,l,e,v)for (n,l,e),v in clean(out).items())

@cache(None)
def angular(d,e,k):
    """J(d,e,k) in the four angular periods, allowing either sign of k.

    Additional monomial exponents are x,y,r,1-x,1-y,1-r.
    """
    out=defaultdict(zero)
    def add(p,D,E,K,x=0,y=0,r=0,f=0,g=0,q=0):
        if not p:return
        for (i,w),v in angular(D,E,K):
            out[i,shift(w,(x,y,r,f,g,q))]+=p*v
    if d==e==-1:
        if not k:out[3,(0,)*6]+=one
        if k>0:
            add(1,-1,-1,k-1,-1,-1)
            add(-1,0,-1,k,y=-1,r=1)
            add(-1,-1,0,k,x=-1,r=1)
        if k<0:
            add(1,-1,-1,k+1,1,1)
            add(1,0,-1,k+1,x=1,r=1)
            add(1,-1,0,k+1,y=1,r=1)
    elif e>0:
        add(1,d,e-1,k-1,y=-1,r=-1)
        add(-1,d,e-1,k,x=1,r=-1)
        add(-1,d+1,e-1,k,x=1,y=-1)
    elif d>0 and e<0:
        add(1,d-1,e,k-1,x=-1,r=-1)
        add(-1,d-1,e,k,y=1,r=-1)
        add(-1,d-1,e+1,k,x=-1,y=1)
    elif d>0:
        # D=|p'+y e/(x+y)|^2. Expand even moments of p' and use
        # |p'|^2 = S/(rq)-xy/(rq^2).
        assert e==0
        for j in range(d+1):
            p=comb(d,j)*rising(h+d-j,j)/rising(h,j)
            for l in range(j+1):
                add(p*comb(j,l)*(-1)**(j-l),0,0,k-l,
                    x=j-l,y=2*d-j-l,r=-j,q=-2*d+l)
    elif d==e==0:
        p=-one/2
        for i in range(1,k):p*= (i-1-2*b)/(i-b)
        for i in range(k,1):p*= (i-b)/(i-1-2*b)
        out[0,(1-k,1-k,-1,0,0,k-2)]+=p
    elif min(d,e)<-1:
        # Integrate the Laplacian by parts on the sole angular pole.
        # Delta |p|^(-2a) = 4a(a+1-h)|p|^(-2a-2).
        assert max(d,e)==0
        a=-min(d,e)-1
        D,E=(d+1,e) if d else (d,e+1)
        v=(b-k)/(a*(a+1-h))
        add(v*(2*b-k),D,E,k+1,r=1,q=1)
        add(-v*(b-k-1),D,E,k+2,x=1,y=1,r=1)
    else:
        assert (d,e) in ((-1,0),(0,-1))
        x,y,f,g=(1,0,1,0)if e<0 else (0,1,0,1)
        if k==1:out[2 if e<0 else 1,(-x,-y,0,-f,-g,0)]+=one
        if k>1:
            add((k-1-3*b)/(k-1-b),d,e,k-1,-x,-y,0,-f,-g)
            add(1,0,0,k,-x,-y,1,-f,-g,1)
        if k<1:
            v=Q(1,3) if k==0 else (k-b)/(k-3*b)
            add(v,d,e,k+1,x,y,0,f,g)
            add(-v,0,0,k+1,r=1,q=1)
    return tuple(clean(out).items())

@cache(None)
def t_moment(A,B,z,ell):
    """b/Cs times the T integral, optional (1-zT)^-ell, z=Y or 1-Y."""
    assert A>0 and B>=0 and (bool(z)==bool(ell))
    if ell<=1:return tuple(j2.kernel2(A,B,z))
    out=defaultdict(zero)
    for i,p,q,v in t_moment(A,B,1,ell-1):
        # I_l = (1 + z*d_z/(l-1)) I_{l-1}. H satisfies
        # z*d_z H = b(7-7H - z*H/(1-z)).
        w=v/(ell-1)
        out[i,p,q]+=v+p*w
        out[i,p+1,q-1]-=q*w
        if i:
            out[0,p,q]+=7*b*w
            out[1,p,q]-=7*b*w
            out[1,p+1,q-1]-=b*w
    return tuple((i,p if z==1 else q,q if z==1 else p,v)
                 for (i,p,q),v in clean(out).items())

def radial(key,rows,order,method=None):
    idx,I,J,p,c=key
    tri=p!=P2 if method is None else method!='plain'
    rev=1 in p or (p==P2 and 9 in J)
    k=I.count(15)
    ell=sum(1 for j in J if j&8)
    assert set(J)<={5,7,9,13}
    if rev:assert not J or set(J)in ({9},{7})
    if tri and ell:assert J==(9,) and rev
    z=2 if rev else (1 if ell else 0)
    weights=defaultdict(zero)
    for j,X,D,n,d,rho in rows:
        assert not rho
        assert p==tuple(t for t,u in enumerate(D)if u<0)
        deg=degree(I,J,X)
        assert order<=-deg<=2*order
        if rev:X,D=swap(X,D)
        weights[tuple(X),tuple(D),deg]+=Q(n,d)*b**j
    out=defaultdict(zero)
    for ((x,y,r,e),D,deg),P in clean(weights).items():
        if p in (P2,P3,PM):assert D[0]==D[2]==-1
        else:assert min(D[0],D[2])<0 and max(D[0],D[2])>=0
        assert min(D[1],D[4],D[3]+int(tri))>=0
        labels=(0,)*D[1]+(1,)*(D[3]+int(tri))+(2,)*D[4]
        for n,l,(dx,dy,dr,a,u,v),w in gaussian(labels,tri):
            if tri:
                m=k-n
                arg=(1+e-2*n-l,n+l,2+k-e+ell-deg,-m,m-1,
                     e-k-n-l-3-J.count(7)-ell+deg,2+y)
                s=m+1-v
                yy=dy
            else:
                assert not l
                arg=(z,ell,3+k-e+ell-deg,1+e-n)
                s=k-v
                yy=2+y+dy
            tag=(arg,x+2+dx,yy,r+1+dr,0,-J.count(5),0,a+D[0],u+D[2],s)
            out[tag]+=P*w*factor(k,n,tri)
    return clean(out),tri,bool(9 in J)

def first(rec):
    U=defaultdict(zero)
    for (arg,x,y,r,f,g,q,d,e,k),v in rec.items():
        for (i,t),w in angular(d,e,k):
            U[arg,i,shift(t,(x,y,r,f,g,q))]+=v*w
    B=clean(U)
    return jb.reduce_both(B,first_only=True),len(B)

@cache(None)
def system(kind):
    if kind=='plain':return j2.base2(False)[0]
    if kind=='reverse':return j2.base2(True)[0]
    if kind=='tri':return ex.final_system()
    if kind=='moving':return jm.coupled(jm.push(jm.moving()))
    raise ValueError(kind)

@cache(None)
def t_reduce(rev):
    return j3.tperiods(jm.moving()[:3] if rev else None)

def second(T,tri,rev,stats):
    Y=defaultdict(zero)
    if not tri:
        for ((z,ell,A,B),i,(x,y,u)),w in T.items():
            for j,p,q,v in t_moment(A,B,z,ell):
                Y[0,i+16*j,(x+p,y+q,u)]+=v*w*b*b
        return clean(Y)
    W=defaultdict(zero)
    for (arg,i,(x,y,u)),w in T.items():
        if rev:
            for (j,a,d,t,p),v in jm.wfull(arg).items():
                W[i,x,y+p,u,(j,a,d,t)]+=v*w
        else:
            for z,v in j3.armint(arg).items():W[i,x,y,u,z]+=v*w
    W=clean(W)
    stats['w_rows']=len(W)
    import os
    if os.getenv('V20RFBEAM_SERIAL'):
        project=t_reduce(rev)
        for (i,x,y,u,z),w in W.items():
            for (j,p,q),v in project(*z).items():
                Y[0,j*16+i,(x+p,y+q,u)]+=v*w
        Y=clean(Y)
    else:
        from v20rfbeam_project import project
        Y=project(W,rev,stats)
    dim=256 if rev else 128
    # In the moving chart g=(t-Y)/(1-Y) introduces redundant powers of
    # Y,1-Y,1+Y. Check that a zero-mode coefficient vanishes as a rational
    # function, not merely as a formal sum in three dependent variables.
    loose=defaultdict(zero)
    for (_,i,key),v in Y.items():
        if i<dim:continue
        for (a,d,z),w in jb.apart(1,key).items():
            assert not any(z)
            loose[i,a,d]+=v*w*(-1)**(key[1]%2)
    residual={k:v for k,v in loose.items()if any(v[j]for j in range(8))}
    stats['resonant']=len(residual)
    if residual:
        (results/'v20rfbeam_resonance.json').write_text(json.dumps([
            [*k,list(map(str,v.coeffs()))]for k,v in residual.items()]),encoding='utf8')
        assert not residual,(len(residual),list(residual.items())[:1])
    return {k:v for k,v in Y.items()if k[1]<dim}

def reduce(key,rows,order,method=None,verbose=False):
    rec,tri,rev=radial(key,rows,order,method)
    kind=('moving'if rev else 'tri')if tri else ('reverse'if rev else 'plain')
    stats=dict(source_rows=len(rows),radial_rows=len(rec),kind=kind)
    if verbose:print('radial',stats,flush=True)
    T,stats['angular_rows']=first(rec)
    stats['r_rows']=len(T)
    if verbose:print('r',stats,flush=True)
    Y=second(T,tri,rev,stats)
    stats['Y_rows']=len(Y)
    if verbose:print('before Y',stats,flush=True)
    final=ex.reduce_y(Y,system(kind),shift0=0)if Y else {}
    stats['final_rows']=len(final)
    stats['min_order']=min((k for v in final.values()for k,c in enumerate(v)if c),default=9)
    assert stats['min_order']>=1,stats
    return stats,[[j,l,list(map(str,v[:8]))]for (idx,j,l),v in sorted(final.items())]

