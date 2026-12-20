"""Join all supports that give the same letters after x+y=1 and r+s=z."""
from v20rfseven_vector import *
from v20rfseven_prod import Plan,compare,reduce_pair
import os
families={
    '04':('e04_j13','e04_j12_13'),
    '24':('e24_j13','e24_j12_13'),
    'j7':('e24_j7',),
    'j3':('e24_j3',),
    'j12':('e24_j12',),
    'bare':('e24_jnone',),
    'plain':('e24_jnone','e24_j3','e24_j7','e24_j12')}
def joint(tag,subset=None,pack=5,mode='source',limited=False,show=True):
    if limited:
        while available()<=6:time.sleep(12)
    out=archive('native_union');done=archive('native_pair')
    covered={(k,v['c'])for v in out.values()for k in v['components']}
    for i in (0,1,2,4):done.update(archive('native_bare'+str(i)))
    G=info('native')['groups']
    names=families[tag]
    p=tuple(G[names[0]]['p'])
    assert all(tuple(G[n]['p'])==p for n in names)
    K=tuple(sorted({q for n in names for q in G[n]['K']}))
    W=defaultdict(dict);S=defaultdict(dict)
    for n in names:
        nums,parts=get('native',n)
        for c,rows in parts.items():
            if subset is not None and c not in subset:continue
            key=tag+'.'+str(c)
            if (n,c)in covered:continue
            assert key not in out,key
            if n+'.'+str(c)in done:continue
            S[c][n]=sum(nums[c].values())
            for u,v in rows.items():
                if u[-1]<2 and v:
                    assert u not in W[c]
                    W[c][u]=v
    if not S:return
    ids=sorted(S)
    piv,relations=independent(W,ids)
    print('group',tag,ids,piv,[len(W[i])for i in piv],int(usage()[1]),flush=True)
    start=monotonic()
    R=Raw(p,K)
    X=[W[i]for i in piv]
    if X and mode=='source':
        # Exact values of both channels for a sample of *each* angular support.
        U={}
        for u,row in zip(piv,X):
            for v,w in row.items():U.setdefault((v[0],v[1],v[3]),(v,w))
        test=dict(list(U.values())[:42])
        compare(reduce_pair(R,test),Plan(R).expression(test),True)
        from v20rfseven_raw import tensors
        R._tensor.cache_clear()
        tensors.cache_clear()
        gc.collect()
    vals=reduce4all(R,X,show,pack,mode=='source')if X else []
    sol=dict(zip(piv,vals))
    for c in ids:
        val,pole=[sumkeys((q,sol[i][j])for i,q in relations[c].items())for j in (0,1)]
        Z,P=scale_values('native',val,pole)
        cert=sol[c][2]if c in sol else dict(linear=relations[c])
        out[tag+'.'+str(c)]=dict(name=tag,c=c,b=Z,rho_minus1=P,audit=cert,components=S[c])
    save('native_union',out)
    print('saved',tag,ids,round(monotonic()-start,2),int(usage()[1]),flush=True)
def go(groups,cols=None,limited=False,pack=5,mode='source'):
    for tag in groups:
        parts=[cols]if cols is not None or tag!='plain'else [[6,4],[0],[1],[2]]
        for part in parts:
            joint(tag,part,pack,mode,limited)
            gc.collect()
if __name__=='__main__':
    from v20rfseven_guard import install
    import argparse
    install()
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='+',choices=list(families))
    p.add_argument('--cols',nargs='+',type=int)
    p.add_argument('--limited',action='store_true')
    p.add_argument('--pack',type=int,default=5)
    p.add_argument('--mode',default='source')
    go(**vars(p.parse_args()))

