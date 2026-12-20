"""Audit the native integer recurrence on all intermediate matrices and final periods."""
from itertools import product
from math import prod
from types import SimpleNamespace
from v20rthree_native import compare,principal,split_size,F,native,driver
from v20rthree_push import verify_beta
from v20rthree_zero import save,R


def taylor():
    roots=(0,2,5,11)
    data=SimpleNamespace(one=(F.Q(1),()),
            delta={(i,j):(F.Q(y-x),())for i,x in enumerate(roots) for j,y in enumerate(roots) if i!=j})
    x=F.Q(3,2)
    count=0
    for d in product(range(-3,3),repeat=4):
        P=[q*(x+roots[i])**k for i,k,(q,t) in principal(data,d)]
        assert sum(P)==prod((x+s)**n for s,n in zip(roots,d))
        assert len(P)==split_size(d)
        count+=1
    return dict(roots=roots,argument=str(x),tests=count)


def four_roots():
    O=R.E.Ordinary((5,12,15,21,29))
    L=F.Stage(O.D,(3,2,5,4,1,0))
    n,nc=4,2
    z=F.mzv(n)
    L.advance(z.base,z,True)
    U=F.Reduction(L,n)
    assert len(U.act)==4 and None not in U.act
    tab={}
    for i,d in enumerate(product(range(3),(-1,-2),(-1,-2),(-1,-2)),1):
        h=[0]*U.x.n
        for j,t in zip(U.act,d):
            h[j]=t
        tab[tuple(h)]=F.Mat((n+1)*nc,1,[F.Q((i-j)*(i+j),1+i+j)for j in range((n+1)*nc)])
    A,m=F.transfer(tab,L,n,nc,False,lambda B,k,d:B)
    B,_=native(tab,L,n,nc,False,False,8000)
    packed=dict(tab)
    C,_=native(packed,L,n,nc,False,False,8000,consume=True,pack_at=0)
    assert C==B and all(isinstance(x,bytes)for x in packed.values())
    # The direct Taylor coefficients and recursive split can retain
    # distinct powers of algebraically dependent root differences.
    for j in range(3):
        t=[F.Q(i+j+2,i+5)for i in range(12)]
        base=[F.pp(k)(*t)for k in U.y.keys]
        def val(table):
            return sum((M*prod(a**b for a,b in zip(base,v))for v,M in table.items()),
                       F.zero(nc*(n+1),L.E.ncols()))
        assert val(A)==val(B),(j,len(A),len(B))
    return dict(inputs=len(tab),partial=m,outputs=[len(A),len(B)],ranks=[L.n,L.E.ncols()],points=3,packed=True)


def folded_three_axes():
    """Check every entry of a rank-four stage after packing and exact addition."""
    import v20rthree_zero as Z
    from v20rthree_chart import normalize
    orbit=Z.orbits()[58]
    e=tuple(t for t in orbit["members"][58][0] if t!=3)
    D,_,order,_=normalize(58,orbit["paths"][0],e,{})
    z=F.mzv(4)
    C=z.base
    for i in range(3):
        L=F.Stage(D,order[i:])
        D,C=L.advance(C,z,i<2)
    U=F.Reduction(L,4)
    assert L.s==4 and U.y.n==8 and len(L.order)==4
    tab={}
    for i in range(12):
        a=tuple((i*j+j*j+3*i)%4-2 for j in range(U.x.n))
        t=list(a)
        t[U.act[0]]=i%4-1
        t[U.act[1]]=-1-i//4
        tab[tuple(t)]=F.Mat(5,L.n,[F.Q(i*j-3,1+i+j)for j in range(5*L.n)])
    A,_=native(tab,L,4,1,False,False)
    B,_=native(dict(tab),L,4,1,False,False,consume=True,pack_at=0)
    import zlib
    from v20rthree_pack import absorb,finish
    from v20rthree_blocks import relation
    W={}
    absorb(W,A)
    absorb(W,A)
    Y=finish(W,relation(U),U.y.keys,5,L.E.ncols())
    T={k:F.Mat(5,L.E.ncols(),list(map(F.Q,zlib.decompress(v).decode("ascii").split())))for k,v in Y.items()}
    G,_=native(dict(tab),L,4,1,False,True,320,consume=True,pack_at=0,stream_at=0)
    P={k:F.Mat(5,L.E.ncols(),list(map(F.Q,zlib.decompress(v).decode("ascii").split())))for k,v in G.items()}
    for j in range(3):
        t=[F.Q(i+j+2,i+5)for i in range(12)]
        base=[F.pp(k)(*t)for k in U.y.keys]
        def val(table):
            return sum((M*prod(a**b for a,b in zip(base,v))for v,M in table.items()),
                       F.zero(5,L.E.ncols()))
        assert val(A)==val(B)==val(P) and val(T)==2*val(A)
    return dict(inputs=len(tab),ranks=[L.n,L.E.ncols()],outputs=[len(A),len(B),len(T),len(P)],points=3)


def large_entries():
    H=10**35+1
    a=10**26+3
    c=-10**45+7
    fields=[3,1,1,1,1,1,1,1,H,1,0,a,0,0,1,0,1,0,0,1,0,0,c,0,0,0,"1/2","-2/3","5/7"]
    lines=driver()(" ".join(map(str,fields)).encode("ascii")).splitlines()
    D,peak=map(int,lines[0].split())
    assert D==42 and list(map(int,lines[1].split()))==[0,21*a*c,-28*a*c*H,30*a*c*H**2]
    return dict(input_denominator=D,peak=peak,transition_digits=len(str(abs(c))))


def run():
    audit=[compare(k)for k in (3,19,147)]
    assert sum(len(t["profile"]) for t in audit)==15
    periods=[verify_beta(k)for k in (13,147)]
    save(R.results/"v20rthree_native_check.json",dict(matrices=audit,periods=periods,taylor=taylor(),
                                                     four=four_roots(),large=large_entries(),folded=folded_three_axes()))


if __name__=="__main__":
    run()
