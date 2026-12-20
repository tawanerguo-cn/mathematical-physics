"""Finish outstanding ordinary-region orbits using exact adjacent-mass splits."""
from v20rhard_adjacent import *
from v20rhard_finish import checkpoint,pending,save
from v20rhard_compact import tight
def selected(k):
    o=orbits()[k]
    if len(o['modes'])!=1 or pending(k).exists():return []
    e=o['members'][k][0]
    best=min(options(e,o['gauge']),default=None,key=lambda t:t[0])
    if best is not None and best[0]<o['cost']:return best[1]
    return []
def compute_adj(k,raw,info,P,transport=tight,show=False):
    t=time.monotonic();o=orbits()[k]
    X=source(k,raw);ctx.cap=max(ctx.cap,18)
    b,profile=solve_adjacent(X,P,o['gauge'],transport,show)
    return dict(key=k,seed=o['seed'],gauge=o['gauge'],members=info,branches=profile,
                b=b,seconds=round(time.monotonic()-t,3))
def run_high(keys=None,show=False,transport=tight):
    O=orbits()
    if keys is None:keys=sorted((k for k in O if not path(k).exists()),key=lambda k:(O[k]['cost'],k))
    R,I=prepare(keys)
    start=time.monotonic()
    print('high',len(keys),keys,flush=True)
    errors=[]
    for k in keys:
        P=selected(k);trace('high',k)
        try:
            if P:
                z=compute_adj(k,R.pop(k),I[k],P,transport,show)
                save(path(k),z)
            else:z=checkpoint(k,R.pop(k),I[k],show,transport)
            print('orbit',k,len(I[k]),'plan',[(b['pair'],b['cost'])for b in P],z['seconds'],round(time.monotonic()-start,2),flush=True)
        except DenseStage as err:
            print('deferred dense',k,err,flush=True);errors.append(k)
        cacheclear();gc.collect()
    if errors:raise ArithmeticError(('dense remaining',errors))
def cross(keys):
    R,I=prepare(keys)
    for k in keys:
        o=orbits()[k];e=o['members'][k][0]
        P=min(options(e,o['gauge']),key=lambda t:t[0])[1]
        T=compute_adj(k,R[k],I[k],P,tight,False)
        ref=json.loads(path(k).read_bytes())['b']
        for c in set(T['b'])|set(ref):
            checkeq({'b':T['b'].get(c,{})},{'b':ref.get(c,{})})
        print('matched',k,P[0]['pair'],T['seconds'],flush=True)
if __name__=='__main__':
    if '--cross'in sys.argv:cross(list(map(int,sys.argv[2:])))
    elif len(sys.argv)>1:run_high(list(map(int,sys.argv[1:])),True)
    else:run_high()
