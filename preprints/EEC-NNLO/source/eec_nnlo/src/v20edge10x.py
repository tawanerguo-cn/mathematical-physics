"""J10 Euler branch p=(0,4), reflected to (1,4) with J6."""
import gc
import json
from v20jthirteen_axes import axis
from v20edge10f import partition, keys, ctx, solve, results, FractionChart, audit0
from v20jthirteen import RatioFraction

K=((13,15,15),(0,4),(10,))
ORDER=(11,3,8,4,0,1)


def inputs(c):
    ctx.cap=max(ctx.cap,16)
    G,H=partition(keys[1],c)
    data=H[K]
    L=[(n,(x,y,s,r),(b,a,d,v,e),q,i)for n,(x,y,r,s),(a,b,v,d,e),q,i in data]
    R=RatioFraction(K[0],(1,4),(6,))
    D,A=R.lean(R.expression(c,L))
    T=FractionChart(*K)
    D0,A0=T.lean(T.expression(c,data))
    before=audit0(D0,A0,(11,3,0,4,7,2))
    return D,A,dict(c=c,count_per_mass=len(data),G=list(map(str,G.coeffs())),original_audit=before)


def parent_ratio(c):
    D,T,meta=inputs(c)
    N,B=axis(D,T,(0,8),(0,1,2,3,4,8,11))
    return N,B,meta


def run(colors=(0,1,2)):
    path=results/'v20edge10x.json'
    doc=dict(source=keys[1],targets=[K],combined='single',divided_by_G=False,colors={})
    if path.exists():doc=json.loads(path.read_text(encoding='utf8'))
    for c in colors:
        data=solve(c,ORDER,show=True,rescale=False,source=parent_ratio)
        doc['colors'][str(c)]=data
        path.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf8')
        print('done',c,data['b']['-2'],flush=True)
        gc.collect()


if __name__=='__main__':
    import sys
    run(tuple(map(int,sys.argv[1:])) or (0,1,2))
