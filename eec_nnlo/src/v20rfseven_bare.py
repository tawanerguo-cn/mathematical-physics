"""Subdivide the largest no-recoil 12/23 groups by angular degree.

Each sub-integral is regularized in the original uniform rho convention.
The complete result is written only after checking an exclusive partition.
"""
import os,sys
from v20rfseven_guard import install,memory
if __name__=='__main__':install()
from v20rfseven_vector import *
from v20rfseven_raw import tensors

def sector(D):
    n=sum(max(0,t)for t in D)
    if n<=2:return 0
    if n==3:return 1
    assert n==4
    return 2 if D[0]>=2 else 3 if D[0]==1 else 4

def partial(c,s,X,mode,show,pack):
    # Split only between distinct angular-derivative blocks. The zero- and
    # first-regulator powers of a row always travel together.
    from hashlib import sha256
    q=int(os.getenv('V20RFSEVEN_SLICE','1'))
    blocks=defaultdict(dict)
    for u,v in X.items():blocks[u[3]][u]=v
    cells=[{}for i in range(min(q,len(blocks)))]
    for d,h in sorted(blocks.items(),key=lambda t:(-len(t[1]),t[0])):
        min(cells,key=len).update(h)
    assert sum(map(len,cells))==len(X)
    key='slice_%s_%s_%s'%(c,s,q)
    prev=archive(key)
    for i,part in enumerate(cells):
        digit=str(i)
        sig=sha256(repr(sorted((k,str(v))for k,v in part.items())).encode()).hexdigest()
        if digit in prev:
            assert prev[digit]['sha256']==sig
            continue
        R=Raw((2,4),())
        print('part',i,'of',len(cells),len(part),flush=True)
        (V,P,a),=reduce4all(R,[part],show,pack,mode=='source')
        V,P=scale_values('native',V,P)
        prev[digit]=dict(b=V,rho_minus1=P,audit=a,sha256=sig)
        save(key,prev)
        del R
        tensors.cache_clear();gc.collect()
    assert len(prev)==len(cells)
    V,P=[sumkeys((1,{int(j):sy.sympify(v)for j,v in p[t].items()})for p in prev.values())for t in ('b','rho_minus1')]
    return V,P,dict(slices=key)
def projection(c,groups=None,show=True,mode='raw',pack=5):
    label='e24_jnone';key=label+'.'+str(c)
    if any(v['c']==c and label in v['components']for v in archive('native_union').values()):return
    if key in archive('native_pair'):return
    dest='bare_'+str(c)
    record=archive(dest)
    nums,Y=get('native',label)
    W=Y[c]
    parts=defaultdict(dict)
    for k,v in W.items():
        s=sector(k[3])
        if v and k[-1]<=1:parts[s][k]=v
    coverage=set(parts)
    assert sum(map(len,parts.values()))==sum(1 for k,v in W.items()if v and k[-1]<=1)
    for s in sorted(coverage if groups is None else groups):
        if str(s)in record:continue
        t0=monotonic()
        print('bare',c,s,len(parts[s]),int(usage()[1]),flush=True)
        if int(os.getenv('V20RFSEVEN_SLICE','1'))>1:
            V,P,a=partial(c,s,parts[s],mode,show,pack)
        else:
            R=Raw((2,4),())
            (V,P,a),=reduce4all(R,[parts[s]],show,pack,mode=='source')
            V,P=scale_values('native',V,P)
            del R
        record[str(s)]=dict(group=s,terms=len(parts[s]),b=V,rho_minus1=P,audit=a)
        save(dest,record)
        tensors.cache_clear();gc.collect()
        print('bare done',c,s,round(monotonic()-t0,1),int(usage()[1]),flush=True)
    if not all(str(s)in record for s in coverage):return
    assert set(map(str,coverage))==set(record)
    V,P=[sumkeys((1,{int(j):sy.sympify(v)for j,v in p[t].items()})for p in record.values())for t in ('b','rho_minus1')]
    save('native_bare'+str(c),{key:dict(name=label,c=c,counts=dict(nums[c]),b=V,rho_minus1=P,audit={'cells':sorted(coverage)})})

if __name__=='__main__':
    import argparse
    g=argparse.ArgumentParser()
    g.add_argument('colors',nargs='+',type=int)
    g.add_argument('--groups',nargs='+',type=int)
    g.add_argument('--mode',default='raw')
    g.add_argument('--pack',default=5,type=int)
    args=g.parse_args()
    for c in args.colors:projection(c,args.groups,True,args.mode,args.pack)

