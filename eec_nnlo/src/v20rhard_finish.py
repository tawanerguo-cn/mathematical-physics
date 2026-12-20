"""Checkpoint the expensive orbits and their individual divided-difference branches."""
from v20rhard_shared import *
from v20rhard_tidy import tidy
def save(p,obj):
    tmp=p.with_suffix('.part')
    tmp.write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    os.replace(tmp,p)
def pending(k):return results/f'v20rhard_pending_{k}.json'
def checkpoint(k,raw,info,show=False,transport=tidy):
    o=orbits()[k];p=pending(k)
    z=json.loads(p.read_text(encoding='utf8'))if p.exists()else dict(key=k,seed=o['seed'],gauge=o['gauge'],members=info,branches=[],b={},seconds=0)
    start=time.monotonic()
    T=source(k,raw)
    for j,plan in enumerate(o['modes']):
        if j<len(z['branches']):continue
        D,S,s,order,fu=precompute(k,T,j)
        V,prof=cautious(D,S,s,order,fu,show,transport)
        for c,t in V.items():
            R=z['b'].setdefault(str(c),{})
            for i,v in t.items():
                R[str(i)]=str(sy.expand(v+sy.sympify(R.get(str(i),'0'))))
        z['branches'].append(dict(plan=plan,explicit=s,fused=fu,profile=prof))
        z['seconds']=round(z['seconds']+time.monotonic()-start,3);start=time.monotonic()
        if len(o['modes'])>1:
            save(p,z);print('branch',k,j+1,len(o['modes']),z['seconds'],flush=True)
    z['b']={c:{a:v for a,v in row.items()if v!='0'}for c,row in z['b'].items()}
    save(path(k),z)
    if p.exists()and p.name==f'v20rhard_pending_{k}.json':p.unlink()
    return z
def finish(keys=None,show=False):
    O=orbits()
    if keys is None:keys=sorted((k for k,v in O.items()if not path(k).exists()),key=lambda k:(O[k]['cost'],k))
    start=time.monotonic()
    R,I=prepare(keys)
    print('batch',len(keys),sum(len(t)for t in I.values()),round(time.monotonic()-start,1),flush=True)
    for n,k in enumerate(keys):
        trace('orbit',k)
        C=candidates(k)
        if C and sum(t['cost']for t in C)<O[k]['cost']:
            z=compute_common(k,R.pop(k),I[k],show,tidy)
            save(path(k),z)
        else:z=checkpoint(k,R.pop(k),I[k],show)
        print('orbit',n,k,len(z['members']),len(z['b']),z['seconds'],round(time.monotonic()-start,1),flush=True)
        cacheclear();gc.collect()
if __name__=='__main__':
    args=sys.argv[1:]
    if args and args[0]=='up':
        O=orbits()
        finish(sorted((k for k in O if O[k]['cost']<=int(args[1])and not path(k).exists()),key=lambda k:(O[k]['cost'],k)))
    elif args:finish(list(map(int,args)),True)
    else:finish()
