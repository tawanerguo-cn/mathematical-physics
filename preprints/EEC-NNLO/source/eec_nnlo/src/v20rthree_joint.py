"""Integrate out a decoupled Schwinger ratio when the two detector forms coincide."""
from collections import defaultdict
from functools import lru_cache
import v20rthree_zero as Z

R,E,P=Z.R,Z.E,Z.P


@lru_cache(None)
def ratio(a,b):
    assert min(a,b)>0
    def gamma(t,s):
        v,p=R.K.gamma_int(t,s)
        assert not p
        return v
    return P((gamma(a,2)*gamma(b,2)/gamma(a+b,4)).coeffs())


def strip(D,S,s,order,fused):
    """The x^0 input of orbit 23 has only the detector incidences 0 and 3."""
    assert fused and max(order)==4
    w=E.ring().gens()[4]
    q=E.fkey(w)
    p=E.fkey(1+w)
    assert D[p][0,0]==-4 and D[q][0,0]==2
    keys=E.Set(D)
    i,j=keys.lookup[p],keys.lookup[q]
    keep=[t for t in range(len(keys.keys))if t not in (i,j)]
    Dt={k:v for k,v in D.items()if k!=p and k!=q}
    assert not any(E.deg(k)[4]for k in Dt)
    out={}
    for c,B in S.items():
        H=defaultdict(P)
        for m,y in B.items():
            b=m[j]+1
            a=-m[i]-b
            h=tuple(m[r] for r in keep)
            H[h]+=y*ratio(a,b)
        out[c]={h:y for h,y in H.items()if y}
    return Dt,out,s,tuple(i for i in order if i!=4),False


def check():
    from v20rthree_push import cached_branch,fast_step
    R.ctx.cap=18
    raw,_=Z.prepare([23])
    # An actual 01^2 row of this family has a small nonempty numerator.
    tab={e:[next(t for t in L if t[2][0]==2)]for e,L in raw[23].items()}
    polys=Z.create_polys(tab)
    for plan in Z.orbits()[23]["paths"]:
        U=cached_branch(polys,plan)[:5]
        H=strip(*U)
        A,_=Z.F.runbranch(*U,False,fast_step)
        B,_=Z.F.runbranch(*H,False,fast_step)
        assert A==B,(A,B)
        print("matched",plan["knots"],sum(map(len,U[1].values())),sum(map(len,H[1].values())),flush=True)


if __name__=="__main__":
    check()
