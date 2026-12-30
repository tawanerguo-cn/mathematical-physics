"""Check the 159 change of Schwinger coordinate and the packed lattice reductions."""
from itertools import product
import zlib
import mpmath as mp
import v20rthree_zero as Z
from v20rthree_adj import planned
from v20rthree_chart import normalize
from v20rthree_shared import plans
from v20rthree_pack import Row,plane,groups
from v20jthirteen_fast import combine_axis
from v20rthree_blocks import lattice
from v20rthree_flat import Vector,Cell,Chunk,Spool

F,E,Q=Z.F,Z.E,Z.Q


def packed():
    # Include negative exponents, the projective unit, and a nontrivial
    # unimodular change of basis, with two different matrix columns.
    A={(i,j,k):F.Mat(3,2,[Q((i+3)*(k+2)-j*n,n+5)for n in range(6)])
       for i,j,k in product(range(-4,5),range(-4,5),range(-2,3))}
    B={k:Row(v)for k,v in A.items()}
    meta=[]
    for t in ((0,1,2),(3,0,2),(2,1,3)):
        left=combine_axis(A,t)
        right=plane(B,t)
        assert left=={k:v.matrix()for k,v in right.items()}
        meta.append(len(right))
    rel=((1,-1,1),(1,0,-1),0,1)
    left=lattice(A,rel)
    right=lattice(B,rel,plane)
    assert left=={k:v.matrix()for k,v in right.items()}
    chunks=list(groups(B,[1],limit=1))
    Y={}
    for chunk in chunks:
        Y.update(plane(chunk,(3,0,2)))
    assert combine_axis(A,(3,0,2))=={k:v.matrix()for k,v in Y.items()}
    C={}
    for k,v in A.items():
        d=1+sum(abs(x)for x in k)
        den=(30*d,56*(d+1),90*(d+2))
        nums=tuple(int(x*den[i//2])for i,x in enumerate(v.entries()))
        C[k]=Cell(Vector(nums,den,2))
    H=lattice(C,rel,plane)
    restored={k:F.Mat(3,2,list(map(Q,zlib.decompress(v.data).decode("ascii").split())))for k,v in H.items()}
    assert left==restored
    spool=Spool(Z.R.results.parent/"build")
    try:
        raw=tuple((i**19)*(-1)**i for i in range(100))
        u=Cell(Vector(raw,(1,2,3,4,5),20))
        v=Cell(Vector(raw,(3,4,5,6,7),20))
        z=(u+v).data
        u.spill(spool)
        v.spill(spool)
        assert isinstance(u.raw,Chunk)and isinstance(v.raw,Chunk)
        assert (u+v).data==z and u.matrix().v==v.matrix().v==raw
    finally:
        spool.close()
    return dict(inputs=len(A),planes=meta,lattice=len(right),chunks=len(chunks),
                integer_lattice=len(restored),spool_bytes=spool.size)


def knot(target):
    b=plans()[159]
    e=(12,13,20,23,29)
    Qs=[]
    for shifted in (False,True):
        p=dict(b,shifted=shifted)
        obj=planned(e,p)
        B,s=obj.expression({target:Z.P([1])})
        assert not s and bool(B)
        D,T,order,info=normalize(159,p,e,{0:B})
        keys=E.Set(D).keys
        point=[Q(i+2,2*i+7)for i in range(12)]
        def value(k,t):
            point[5]=Q(t)
            v=E.pp(k)(*point)
            return mp.mpf(int(v.p))/int(v.q)
        factors=[]
        for k in keys:
            a,b1=value(k,0),value(k,1)
            assert abs(value(k,2)-2*b1+a)<mp.mpf("1e-60")
            factors.append((a,b1-a))
        rows=[(m,mp.mpf(int(v[0].p))/int(v[0].q)) for m,v in T[0].items()if v[0]]
        assert rows
        def integrand(t):
            out=mp.mpf("0")
            for m,c in rows:
                for power,(a,b1)in zip(m,factors,strict=True):
                    if power:
                        c*=(a+b1*t)**power
                out+=c
            return out
        Qs.append(mp.quad(integrand,[0,1,mp.inf]))
    delta=abs(Qs[0]-Qs[1])
    assert delta<mp.mpf("1e-55")*max(abs(t)for t in Qs) and Qs[0]
    return dict(exponents=target,fused=mp.nstr(Qs[0],64),mass=mp.nstr(Qs[1],64),absolute=mp.nstr(delta,6))


def period():
    from v20rthree_push import fast_step
    b=plans()[159]
    e=(12,13,20,23,29)
    target=((3,3,1),(0,)*7)
    terms=[]
    for shifted in (False,True):
        p=dict(b,shifted=shifted)
        obj=planned(e,p)
        B,s=obj.expression({target:Z.P([1])})
        D,T,order,info=normalize(159,p,e,{0:B})
        q,_=F.runbranch(D,T,s,order,obj.fused,False,fast_step)
        terms.append(q)
    assert terms[0]==terms[1] and terms[0][0]
    return dict(exponents=target,b={str(j):str(x)for j,x in terms[0][0].items()})


def run():
    Z.R.ctx.cap=18
    with mp.workdps(74):
        vals=[knot(((5,4,3),v))for v in ((0,)*7,(1,1,1,0,1,0,0),(0,2,0,1,0,1,1))]
    Z.save(Z.R.results/"v20rthree_shared_check.json",dict(packed=packed(),knot=vals,period=period()))
    print("joint Schwinger knots matched",len(vals),flush=True)


if __name__=="__main__":
    run()
