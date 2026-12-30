"""Scalar input for the b=-epsilon, z^(3b) part of bare RV.
Keep each detector in its own chart before the unit factor that restores
the common degree. Inputs already contain the CDR polynomial and factorials.
"""
import json,gzip,sys,time
from collections import Counter,defaultdict
from pathlib import Path
from v20rmv_scalar import measure,Pij,Poly,Q
root=Path(__file__).resolve().parents[1]
res=root/'results';wrk=root/'build/v20r11low'
chains=((0,3),(0,1,3),(0,7),(0,7,15),(0,3,11),(0,3,15),(0,3,11,15),
        (0,1,3,11),(0,1,3,15),(0,1,3,11,15))
def name(N):return ''.join(map(str,N))
def tab(name0):return json.loads((res/('v20r11low_'+name0+'.json')).read_text(encoding='utf8'))
def save(name0,d):
    wrk.mkdir(parents=True,exist_ok=True)
    path=res/('v20r11low_'+name0+'.json')
    part=wrk/(path.stem+'.partial')
    part.write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    part.replace(path)
def memory():
    try:
        import psutil
        return round(psutil.Process().memory_info().rss/2**20,1)
    except ImportError:return None
def files(N):return wrk/(name(N)+'.jsonl')
def prepare():
    wrk.mkdir(parents=True,exist_ok=True)
    handles={N:files(N).open('w',encoding='utf8') for N in chains}
    counts=Counter()
    try:
        with gzip.open(res/'v20rmv_scalar.jsonl.gz','rt',encoding='utf8') as f:
            for s in f:
                c,M,r,key,q=json.loads(s)
                N=tuple(M)
                if tuple(g for g in N if g<8) not in ((0,3),(0,1,3),(0,7)):continue
                handles[N].write(s);counts[name(N),c,r]+=1
    finally:
        for h in handles.values():h.close()
    assert sum(counts.values())==60336
    raw=Counter()
    with gzip.open(res/'v20rmv_raw.jsonl.gz','rt',encoding='utf8') as f:
        for s in f:
            c,E,M,r,_=json.loads(s)
            if tuple(M) in chains:raw[name(M),c,r]+=1
    save('input',dict(chains=chains,scalar=[[n,c,r,v]for (n,c,r),v in sorted(counts.items())],
                      raw=[[n,c,r,v]for (n,c,r),v in sorted(raw.items())]))
    print('included',sum(counts.values()),'raw',sum(raw.values()),'MiB',memory(),flush=True)
def rows(N):
    if not files(N).exists():
        from v20rmv_scalar import get
        for c,_,r,key,p in get(chains=(N,)):yield c,r,key,p
        return
    with files(N).open(encoding='utf8') as f:
        for s in f:
            c,m,r,k,p=json.loads(s)
            assert tuple(m)==N
            yield c,r,tuple(tuple(a)if isinstance(a,list)else a for a in k),Poly([Q(w)for w in p])
def homogeneous(key,det):
    m,k,W,Z,A,nu,eta=key
    assert sum(m)-k-A==-1
    # In the frame of det the pair distance equals one exactly.
    M=tuple(v-int(i==det)for i,v in enumerate(m))
    X=tuple(v+int(i in Pij[det])for i,v in enumerate(W))
    return M,k,X,Z,A,nu,eta
def projected(N,det,lp=False):
    v=defaultdict(Poly);prev=None
    for c,r,key,q in rows(N):
        if c!=prev:
            if prev is not None:yield prev,{k:t for k,t in v.items()if t}
            prev=c;v.clear()
        if lp:
            if not r:v[key]+=q
        elif r:v[homogeneous(key,det)]+=q
        else:
            for a,z in measure(det,key,q):v[homogeneous(a,det)]+=z
    if prev is not None:yield prev,{k:t for k,t in v.items()if t}
def probe():
    for n in chains:
        a=Counter()
        for j in range(3):
            for c,rows0 in projected(n,j):
                for (m,k,x,z,d,v,h),w in rows0.items():
                    pt=(m[0]-(d if 3 in n else 0),m[1],m[2])
                    a[(j,pt,k,z)]+=1
        print(name(n),len(a),sum(a.values()),'min,max',[(min(v),max(v))for v in zip(*(m for j,m,k,z in a))],
              'z',sorted(set(z for j,m,k,z in a)),'MiB',memory(),flush=True)
if __name__=='__main__':
    if 'prepare' in sys.argv:prepare()
    if 'probe' in sys.argv:probe()
