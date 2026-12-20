"""Single-s finite part of f1 for the U edge. Dummy parameter e plays the role of b."""
from v20last import *
from v20jetdbl_general_prepare import terminal,roots
from v20jetdbl_general import close as resolved
import time
def polynomials():
    M,R,Y,k,V=ring().gens()[:5]
    A=1+M+k*M;D=(1+R)*(1+Y)+M
    C=(1+Y)*(1+V)+R*Y*V;E=(1+R+M)*(1+V)+R*M*V;F=1+k+k*V
    return M,R,Y,k,V,A,D,C,E,F
def data(i,j,extra=0):
    M,R,Y,k,V,A,D,C,E,F=polynomials()
    logs=[[(C,1),(1+Y,-1),(1+V,-1)],[(E,1),(1+R+M,-1),(1+V,-1)],[(F,1),(1+k,-1),(1+V,-1)]]
    lv=[(V,1),(1+V,-1)]
    mu=[3,1,1]
    one=eye(4)
    u=zero(4);u[1,0]=u[3,2]=1
    w=zero(4);w[2,0]=w[3,1]=1
    conn={}
    W=[(Y,1),(1+M,1),(M,-1),(1+k,-2),(A,-3),(D,-4),(V,-1),(1+V,-1)]
    Qextra=[(R,1),(Y,1),(V,1),(1+Y,-1),(1+V,-1)]
    for q in [M,R,Y,k,V]:add(conn,q,zero(4))
    for q,n in W+Qextra:add(conn,q,zero(4))
    for q in [M,1+k]:add(conn,q,one)
    for q,n in logs[i]:add(conn,q,u,n*mu[i])
    for q,n in logs[j]:add(conn,q,w,n*mu[j]*Q(1,2 if i==j else 1))
    if i==j:
        for q,n in lv:add(conn,q,w,-2*n)
    tab={}
    K=Set(conn)
    for T in [W,W+Qextra]:
        c,g=K.product(T)
        h=zero(8+extra,4);h[0,3]=c
        tab[g]=h
    Z=mzv(7+extra)
    return conn,tab,join(Z.base,zero(3,Z.r)),Z

def mixed02():
    x,g,l,t,v=ring().gens()[:5]
    X,Z,L,T,V=(1+z for z in (x,g,l,t,v))
    j=T+v;d=1+x*Z;D=T*V+x*v
    h=t*L+l;Q0=g*h+t*L
    W=[(g,1),(T,1),(v,1),(j,1),(x,-1),(t,-1),(Z,-4),(L,-3),(V,-1),(d,-3),(D,-4)]
    conn={}
    u=zero(4);u[1,0]=u[3,2]=1
    w=zero(4);w[2,0]=w[3,1]=1
    for q,n in W+[(l,1)]:add(conn,q,zero(4))
    for q in (x,Z):add(conn,q,eye(4))
    for q,n in [(j,3),(V,-3)]:add(conn,q,u,n)
    for q,n in [(g,1),(h,1),(Q0,-1)]:add(conn,q,w,n)
    tab={};K=Set(conn);B=mzv(7)
    for f in [[(Z,1)],[(l,1)],[(x,1),(Z,1),(L,1)]]:
        z,e=K.product(W+f)
        A=zero(8,4);A[0,3]=z;tab[e]=A
    return conn,tab,join(B.base,zero(3,B.r)),B

orders={'00':(3,0,4,2,1),'01':(3,0,4,1,2),'02':(2,0,1,3,4),
        '11':(2,3,4,0,1),'12':(2,1,0,3,4),'22':(1,2,0,3,4)}
def evaluate(key,order=None,show=True,large=False):
    i,j=map(int,key)
    if order is None:order=orders[key]
    D,A,V,Z=mixed02() if key=='02' else data(i,j)
    start=time.monotonic()
    for i,j in enumerate(order):
        if show:print('before',i,j,len(A),V.nrows(),flush=True)
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,L.s,L.flags,'compact',drop,flush=True)
        if i==4:
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            if show:print('last',h.nrows(),h.ncols(),roots(L),flush=True)
            return resolved(L,V,Z,h,show=show)
        D,V=L.advance(V,Z,drop)
        if show:print('rank',V.nrows(),time.monotonic()-start,flush=True)
        if V.nrows()>320 and not large:raise OverflowError(V.nrows())
        from v20jseven_forward import fast
        A=fast(A,L)
    raise AssertionError
def run(key,show=True,order=None,large=False):
    order=tuple(order or orders[key])
    vals=evaluate(key,order,show,large)
    out=dict(key=key,order=order,b={str(j-7):str(sy.expand(v))for j,v in enumerate(vals)if v},
             decimal=[str(sy.N(v,35))for v in vals[-2:]])
    print(out,flush=True)
    assert not any(vals[:-2])
    (results/('v20edgef1_'+key+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    return out

if __name__=='__main__':
    import sys
    for key in sys.argv[1:]:run(key)
