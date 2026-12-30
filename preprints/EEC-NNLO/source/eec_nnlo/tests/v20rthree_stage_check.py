"""Force a stage checkpoint and compare reconstructed periods with a direct pass."""
import zlib
import v20rthree_zero as Z
from v20rthree_push import cached_branch,fast_step
from v20rthree_stage import single,store,load,Packed


def check(key):
    raw,_=Z.prepare([key])
    Z.R.ctx.cap=18
    polys=Z.create_polys(raw[key])
    D,S,s,order,fused,stats=cached_branch(polys,Z.orbits()[key]["paths"][0])
    c=min(S)
    V={c:S[c]}
    path=Z.R.results.parent/"build"/f"v20rthree_stage_test_{key}.json.gz"
    direct,_=Z.F.runbranch(D,V,s,order,fused,False,fast_step)
    seen=False
    try:
        single(D,V,s,order,fused,c,path,False,0)
    except SystemExit as err:
        assert err.code==72
        seen=True
    assert seen
    restored,profile=single(D,V,s,order,fused,c,path,True)
    assert restored==direct
    _,_,A=load(path)
    n=len(A)
    bounds=(0,n//2,n)
    together=Z.Counter()
    for a,b in zip(bounds,bounds[1:]):
        partial,_=single(D,V,s,order,fused,c,precomputed=(path,(a,b)))
        for j,t in partial.get(c,{}).items():
            together[j]+=t
    for j,t in direct[c].items():
        together[j]-=t
    assert not any(Z.sy.expand(t)for t in together.values())
    return dict(key=key,c=c,profile=profile,slices=bounds)


def packed():
    path=Z.R.results.parent/"build"/"v20rthree_stage_test_packed.json.gz"
    raw={(i,):Z.F.Mat(7,5,[Z.Q(0)if j<10+i else Z.Q(i-2*j,1+i+j)for j in range(35)])for i in (2,5,8,16)}
    store(path,[],[],raw)
    _,_,A=load(path,True,0)
    assert isinstance(A,Packed) and A.skip==2 and A.cols==5
    _,_,slice1=load(path,True,0,(1,3))
    assert list(slice1)==list(raw)[1:3]and slice1.skip==3
    A.drop(A.skip)
    for k,p in A.items():
        v=Z.F.Mat(5,5,list(map(Z.Q,zlib.decompress(p).decode("ascii").split())))
        assert v==Z.F.rows(raw[k],range(2,7))
    return dict(packed=len(A),skip=A.skip,cols=A.cols)


if __name__=="__main__":
    Z.save(Z.R.results/"v20rthree_stage_check.json",[check(3),check(147),packed()])
