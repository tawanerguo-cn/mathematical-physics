"""Resource-limited final batches. Special handling for opposite common masks."""
from v20rhard_high import *
from v20rhard_nested import substitute
from v20rhard_tidy import tidy
def nested(k,D,S,order,plan):
    forces={288:((4,5),(3,5,4,2,1,0)),525:((5,6),(2,3,6,5,4,1,0)),612:((4,5),(3,5,4,2,1,0))}
    if k not in forces or plan['cost']<72:return D,S,order,plan
    h,new=forces[k]
    U,B=substitute(D,S,(h,))
    keys=frozenset(x for x in U if len(x)>1)
    opt,_=fullorder(keys,tuple(sorted(new)),True,20,8)
    assert opt and not opt[0]and opt[3]==new,(k,opt)
    return U,B,new,dict(plan,nested=h,order=new,cost=opt[1])
def finish_one(k,L,info,show=False,transport=tidy,force_original=False):
    o=orbits()[k];p=pending(k);gauge=o['gauge'];ctx.cap=max(ctx.cap,18)
    z=json.loads(p.read_bytes())if p.exists()else dict(key=k,seed=o['seed'],gauge=gauge,members=info,
                       branches=[],b={},seconds=0,homogeneous=True)
    start=time.monotonic();P=[]if force_original else selected(k)
    T=source(k,L)
    if P:
        z['b'],z['branches']=solve_adjacent(T,P,gauge,transport,show,True)
        z['seconds']=round(time.monotonic()-start,3)
        return z
    for j,plan in enumerate(o['modes']):
        if j<len(z['branches']):continue
        D,S,s,order,fu=precompute(k,T,j,True)
        D,S,order,plan=nested(k,D,S,order,plan)
        if k in (605,607) and plan['cost']==72:
            order=(4,5,2,3,1,0);plan=dict(plan,order=order)
        trace('branch',k,j,plan['cost'])
        V,prof=cautious(D,S,s,order,fu,show,transport)
        for c,t in V.items():
            R=z['b'].setdefault(str(c),{})
            for i,v in t.items():R[str(i)]=str(sy.expand(v+sy.sympify(R.get(str(i),'0'))))
        z['branches'].append(dict(plan=plan,explicit=s,fused=fu,profile=prof))
        z['seconds']=round(z['seconds']+time.monotonic()-start,3);start=time.monotonic()
        if len(o['modes'])>1:
            save(p,z);print('branch',k,j+1,len(o['modes']),z['seconds'],flush=True)
    z['b']={c:{a:v for a,v in row.items()if v!='0'}for c,row in z['b'].items()}
    return z
def finish_end(keys=None,show=False,check=False):
    o=orbits()
    if keys is None:keys=sorted((k for k in o if not path(k).exists()),key=lambda k:(o[k]['cost'],k))
    R,I=prepare(keys);t=time.monotonic()
    print('end',keys,flush=True);failed=[]
    for k in keys:
        trace('end',k)
        try:
            z=finish_one(k,R.pop(k),I[k],show)
        except DenseStage as ex:
            trace('later',k);failed.append(k);print('deferred',k,ex,flush=True)
        else:
            if check:
                ref=json.loads(path(k).read_bytes())['b']
                for c in set(z['b'])|set(ref):checkeq({'b':z['b'].get(c,{})},{'b':ref.get(c,{})})
            else:save(path(k),z)
            if pending(k).exists():pending(k).unlink()
            print('done',k,z['seconds'],round(time.monotonic()-t,2),flush=True)
        cacheclear();gc.collect()
    if failed:raise ArithmeticError(('dense',failed))
if __name__=='__main__':
    if '--check'in sys.argv:finish_end(list(map(int,sys.argv[2:])),False,True)
    elif len(sys.argv)>1:finish_end(list(map(int,sys.argv[1:])),True)
    else:finish_end()
