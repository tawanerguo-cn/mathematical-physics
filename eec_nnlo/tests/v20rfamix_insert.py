"""Raise I=(7,15) to three masses with T/T on a subleading r=0 face."""
from v20rfamix_ang import one,target,results
import v20rfamix_ang as angular
import v20rfamix_core as core
import v20rfamix_W as weight
from v20rfamix_merge import series,add,vec,sy
import json

def input0(e):
    assert e in (0,2)
    x=(0,0,-1-int(e>0),1+int(e>0))
    d=(0,2,-int(e>0),0,-1)
    return x,d

def blocks(c):
    x,d=input0(c-81)
    H={}
    for i,j,k in ((0,2,0),(0,3,1),(2,3,4)):
        X=list(x);D=list(d)
        X[i]+=1;X[j]+=1;D[k]+=1
        H[1,(),1,tuple(X),tuple(D)]=one
    return H

def direct(e):
    from v20rfseven_four import Raw,solve4
    X,D=input0(e)
    p=tuple(j for j,d in enumerate(D)if d<0)
    V={((7,15),(),X,D,0):one}
    data,poles,audit=solve4(Raw(p,()),V,True)
    assert not any(poles.values()),poles
    return vec(data)

def run(e):
    c=81+e
    angular.blocks=weight.blocks=core.blocks=blocks
    ref=direct(e)
    print('direct',ref,flush=True)
    W=vec(dict(enumerate(weight.evaluate(c),-5)))
    if not (target/f'v20endFAcore_62_{c}.json').exists():core.evaluate(c)
    P=series(target/f'v20endFAcore_62_{c}.json')
    from v20rfamix_run import initialize,run
    initialize()
    if e==2:
        from v20rfamix_rank import P as engine,evaluate
        engine.evaluate4=evaluate
    run(-2,c);run(e+1,c)
    z=series(target/f'v20endFApoleexact_781_1_{c}.json')
    y=series(target/f'v20endFApoleexact_763_{e+1}_{c}.json')
    delta=add(W,P,z,y,{i:-u for i,u in ref.items()})
    out=dict(e=e,ref=ref,W=W,core=P,log=z,harmonic=y,delta=delta)
    print('difference',delta,flush=True)
    (results/f'v20rfamix_insert_{e}.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    assert not delta
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
