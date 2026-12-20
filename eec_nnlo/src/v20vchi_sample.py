"""Twelve exact rational chi samples of hard single and double residues."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from v20rfseven_guard import usage
from v20vchi_trace import grouped,OUT,WORK,write,DST
import v20vchi_weight as wt
import v20backm1rv_fast as fast
import v20backm1rv_euler as eu
import v20backm1rv_join as join
import gzip,json,time,sys
from hashlib import sha256
from unittest.mock import patch
from collections import Counter
import sympy as s

ARCHIVE=DST/'v20vchi_samples.json.gz'
def ident():
    return {p.name:sha256(p.read_bytes()).hexdigest()for p in (OUT,wt.OUT)}
def path(t):
    return WORK/f'sample_0_{t:02d}.json'
def clear():
    for f in (fast.angularpf,fast.ang,fast.euler,eu.integ,eu.seed,eu.step,eu.init,eu.mats):f.cache_clear()
def data0(kind,items):
    return {((tuple(k)if isinstance(k,list)else k),p):s.sympify(x)for k,p,x in items}
def validate(d):
    t=d['chi']
    assert d['hi']==0 and d['sources']==ident()
    old=join.fc.DST/f'sample_-1_{t}.json'
    if not old.exists():return False
    a=json.loads(old.read_text(encoding='utf8'))
    assert a['chi']==t and a['hi']==-1
    for k,pmax in (('single',0),('joint',1)):
        b=data0(k,a[k]);c=data0(k,d[k])
        assert b=={q:v for q,v in c.items()if q[1]<=pmax},(k,t)
    return True
def samples(start=1,end=12):
    WORK.mkdir(parents=True,exist_ok=True)
    tic=time.monotonic()
    src=ident()
    raw=grouped()
    pairs=join.pairtab(raw)
    print('input',len(raw),len(pairs),round(time.monotonic()-tic,3),usage(),flush=True)
    eu.basisint.cache_clear()
    with patch.multiple(eu,BASIS=wt.FULL,reduce=wt.reduce):
        for t in range(start,end+1):
            fn=path(t)
            if fn.exists():
                d=json.loads(fn.read_text(encoding='utf8'))
                assert d['chi']==t and d['sources']==src
                validate(d)
                continue
            D=fast.quick(raw,t,1)
            print('projected',t,len(D),Counter(q.val()for q in D.values()),round(time.monotonic()-tic,3),usage(),flush=True)
            H=eu.evaluate(D,1)
            I=join.joint(pairs,t,2)
            d=dict(chi=t,hi=0,sources=src,single=join.digest(H),joint=join.digest(I))
            ok=validate(d)
            write(fn,d)
            print('evaluated',t,len(H),len(I),ok,round(time.monotonic()-tic,3),usage(),flush=True)
            clear()
    eu.basisint.cache_clear()
    if all(path(t).exists()for t in range(1,13)):
        trial=[json.loads(path(t).read_text(encoding='utf8'))for t in range(1,13)]
        for j,d in enumerate(trial,1):
            assert d['chi']==j
            validate(d)
        write(ARCHIVE,dict(hi=0,scope='Hard X,Y. Unnormalized. Single b powers through 1, intersections through 2.',samples=trial))
if __name__=='__main__':samples(*map(int,sys.argv[1:]))
