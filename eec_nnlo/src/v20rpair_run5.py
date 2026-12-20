"""N=5 high poles, checked wide source arithmetic and separate per-colour ledgers."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_schur import *
from v20rpair_fast import build,padded
from v20rpair_orbit import canonical
from v20rpair_basis import parse,act
from v20rfseven_guard import usage,memory
from v20input import colors
import json,hashlib,subprocess,os,sys,gc,shutil
from math import factorial
MODE=os.environ.get('V20RPAIR_MODE','det')
assert MODE in ('det','old','pack','hold','support')
def prep(k):
    f=build/f'v20rpair_stencil5_{"det" if MODE in ("det","hold","support") else ""}{k}.txt'
    if f.exists():return f
    T=__import__('v20rpair_det').moments(5,k) if MODE in ('det','hold','support')else expansion2(5,k)
    assert len(T)==((1,80,1812,21573,164780) if MODE in ('det','hold','support')else (1,143,3725,44569,329702))[k]
    p=f.with_suffix('.part')
    with p.open('w',encoding='ascii')as g:
        for (i,l,j,t,z),v in T.items():
            p0=padded(v*24)
            assert all(abs(x)<2**63 for x in p0)
            print(k,i,l,j,t,*z,*p0,file=g)
    del T
    expansion2.cache_clear();gc.collect()
    p.replace(f)
    print('stencil',k,usage(),flush=True)
    return f
def source(c):
    file=build/f'v20rpair_src5_{c}.txt'
    if file.exists():return file
    N=5;mw=3 if c in (0,1,6)else 4
    st=[prep(k)for k in range(mw+1)]
    D={}
    for i,g,k in rays():
        if k>N:continue
        for E,w,C0,m,z0 in source_rows(i,g,N,col=c):
            e,x=cancel(E,m)
            if 7 not in e and not (5 in e and 6 in e):continue
            e,x,_,w=canonical(e,x,(0,0,0),w)
            plus(D,(e,x,w),z0)
    print('raw',len(D),usage(),flush=True)
    bins=Counter()
    p=file.with_suffix('.part')
    with p.open('w',encoding='ascii')as g:
        for (e,x,w),v in sorted(D.items()):
            if not v:continue
            R={}
            for xx,sh,w0,u in shifted(w,e,x,False):
                key=canonical(e,xx,sh,w0)
                plus(R,key,v*u)
            for (E,m,sh,k),v0 in sorted(R.items()):
                if not v0:continue
                p0=padded(v0*32*24)
                assert max(abs(u)for u in p0)<2**63 and k<=mw
                print(c,*E,*([0]*(6-len(E))),*m,*sh,k,*p0,file=g)
                bins[k]+=1
    p.replace(file)
    print('source',c,bins,usage(),flush=True)
    return file
def group(c,f):
    cost=(1,143,3725,44569,329702)
    limit=int(os.environ.get('V20RPAIR_COST_CAP','12000000'))
    q=[];W=0;hi=0;idx=0;mask=None
    with f.open('r',encoding='ascii')as g:
        for line in g:
            z=line.split()
            key=tuple(z[1:7])
            if q and (len(q)>30000 or W>limit) and key!=mask:
                yield idx,q,hi
                idx+=1;q=[];W=0;hi=0
            mask=key;k=int(z[20]);W+=cost[k];hi=max(hi,k);q.append(line)
    if q:yield idx,q,hi
def ready(c,idx,q,hi):
    origin=hashlib.sha256(''.join(q).encode()).hexdigest()[:16]
    file=build/f'v20rpair_job5_{c}_{idx}_{origin}.out'
    if file.exists():return file
    label='' if MODE=='old'else '_'+MODE
    file=file.with_name(file.stem+label+file.suffix)
    if file.exists():return file
    for suffix in ('_det','_hold','_pack','_support'):
        other=build/f'v20rpair_job5_{c}_{idx}_{origin}{suffix}.out'
        if other.exists():return other
    if time.time()>float(os.environ.get('V20RPAIR_END','inf')):
        raise SystemExit(f'Budget limit reached before group {c}/{idx}')
    tmp=build/f'v20rpair_job5_{c}{label}.txt'
    with tmp.open('w',encoding='ascii')as f:
        print(5,sum(((1,80,1812,21573,164780)if MODE in ('det','hold','support')else (1,143,3725,44569,329702))[:hi+1]),file=f)
        for k in range(hi+1):
            with prep(k).open('r',encoding='ascii')as g:shutil.copyfileobj(g,f)
        f.writelines(q)
    log=results/f'v20rpair_job5_{c}_{idx}_{origin}{label}.log'
    t0=time.time()
    print('batch',c,idx,len(q),hi,origin,usage(),memory(),flush=True)
    tmpout=file.with_suffix('.part')
    env=os.environ.copy()
    if not idx:env['V20RPAIR_CHECK']='1'
    with log.open('w',encoding='utf8')as g:
        subprocess.run([build/('v20rpair5'+(''if MODE=='old'else MODE)+'.exe'),tmp,str(c),tmpout,build/'v20rpair_axis.txt'],check=True,stdout=g,stderr=g,env=env)
    tmpout.replace(file)
    print('done',c,idx,round(time.time()-t0,1),flush=True)
    return file
def recover(c,idx,q,hi):
    name=hashlib.sha256(''.join(q).encode()).hexdigest()[:16]
    marker=build/f'v20rpair_job5_{c}_{idx}_{name}.split'
    if not marker.exists():
        try:
            yield ready(c,idx,q,hi)
            return
        except subprocess.CalledProcessError as e:
            pattern=f'v20rpair_job5_{c}_{idx}_{name}*.log'
            log=max(results.glob(pattern),key=lambda f:f.stat().st_mtime)
            if len(q)<4 or 'bad_alloc' not in log.read_text(encoding='utf8'): raise
            print('splitting memory-limited block',c,idx,len(q),flush=True)
            marker.write_text(str(len(q)//2),encoding='ascii')
    j=int(marker.read_text(encoding='ascii'))
    for sub,tail in enumerate((q[:j],q[j:])):
        yield from recover(c,str(idx)+'ab'[sub],tail,max(int(row.split()[20])for row in tail))
def run(c):
    axis=build/'v20rpair_axis.txt'
    if not axis.exists():__import__('v20rpair_axis').make()
    src=source(c)
    seq=[]
    for idx,q,hi in group(c,src):
        seq.extend(recover(c,idx,q,hi))
    if not seq:assert c==5;return
    import sympy as s
    vals=[{},{}];jobs=[]
    for p in seq:
        digest=hashlib.sha256(p.read_bytes()).hexdigest()
        jobs.append((p.name,digest))
        for sev,T in enumerate(parse(5,p)):
            if T:
                for k,v in act(5,T,sev).items():plus(vals[sev],k,v)
    for sev,D in enumerate(vals):
        R={k:s.expand(D.get(k,0))for k in range(-6,-1)}
        print(c,sev,R)
        (results/f'v20rpair_pole5_{c}_{sev}.json').write_text(json.dumps(R,indent=2,default=str)+'\n',encoding='utf8')
    import gzip
    meta={'jobs':jobs,'source':hashlib.sha256(src.read_bytes()).hexdigest(),'tables':[p.read_text(encoding='ascii')for p in seq]}
    (results/f'v20rpair_terminal5_{c}.json.gz').write_bytes(gzip.compress(json.dumps(meta).encode(),mtime=0))
if __name__=='__main__':run(int(sys.argv[1]))
