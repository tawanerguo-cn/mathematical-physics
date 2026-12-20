"""Raw b^5 traces on the hard X and Y faces of the m=1 balanced residue."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from functools import lru_cache
from unittest.mock import patch
from contextlib import redirect_stdout
from collections import Counter
from pathlib import Path
from hashlib import sha256
from v20rfseven_guard import usage
import gzip,json,time,io,sys
import v20kernel as ker
import v20backm1rv_face as fc
import v20backm1rv_join as join
from flint import ctx
ctx.threads=1
ROOT=Path(__file__).resolve().parents[1]
DST=ROOT/'results'
OUT=DST/'v20vchi_trace.json.gz'
WORK=ROOT/'build/v20vchi'
def write(path,obj):
    text=(json.dumps(obj,allow_nan=False,separators=(',',':'))+'\n').encode()
    w=path.with_suffix('.part')
    w.write_bytes(gzip.compress(text,mtime=0)if path.suffix=='.gz'else text)
    w.replace(path)
def top():
    old,generate=ker.raw_loop,ker.Family.loop_terms
    count=Counter();bycolor=Counter()
    @lru_cache(None)
    def narrow(src):
        raw=old(src)
        def terms(rows):
            for r in rows:
                _,d,_,E=ker.unpack(r)
                count[d+E[0]]+=1
                if d+E[0]>=5:yield r
        return dict(raw,rows=[(c,e,m,list(terms(w)))for c,e,m,w in raw['rows']])
    def last(obj,col=None):
        for c,j,a,v,n,q in generate(obj,col):
            if j!=5:continue
            bycolor[c]+=1
            # The old hard-face reader stops at j=4. Reindex temporarily
            # and restore one universal b factor after its linear reduction.
            yield c,4,a,v,n,q
    assert len(ker.routes('RV'))==1016
    with patch.object(ker,'raw_loop',narrow),patch.object(ker.Family,'loop_terms',last):
        with redirect_stdout(io.StringIO()):
            T=fc.select(0,1016)
    U={k:(p,w*fc.B)for k,(p,w)in T.items()}
    print('top degrees',dict(count),'j5',dict(bycolor),'groups',len(U),usage(),flush=True)
    return U,dict(input_degree=dict(sorted(count.items())),terms_by_color=dict(sorted(bycolor.items())))
def collect():
    start=time.perf_counter()
    U,stats=top()
    print('trace',round(time.perf_counter()-start,3),flush=True)
    full=fc.merge(fc.read(a,b)for a,b in join.blocks())
    old=fc.fold(full)
    for k,(p,w)in U.items():fc.add_frac(full,k,p,w)
    all=fc.fold(full)
    proof={}
    for lo,hi in join.blocks():
        f=fc.data(lo,hi)
        proof[f.name]=sha256(f.read_bytes()).hexdigest()
    record=dict(scope='Hard X,Y at fixed loop dimension. Reduced face coefficients through raw trace degree 5.',
        colors=fc.colors,source_shas=proof,trace_stats=stats,extra=fc.pack(U),complete=fc.pack(all))
    write(OUT,record)
    print('old and new blocks',len(old),len(all),'time',round(time.perf_counter()-start,2),usage(),flush=True)
def read():
    data=json.loads(gzip.decompress(OUT.read_bytes()))
    assert tuple(data['colors'])==tuple(fc.colors)
    return data
def merged(which='complete'):
    return {k:(p,w)for k,p,w in fc.unpack(read()[which])}
def grouped(which='complete'):
    # Supply one already combined block through the unchanged public reduction.
    rows=fc.pack(merged(which))
    with patch.object(join,'blocks',lambda *args:((0,1016),)),patch.object(fc,'read',lambda a,b:fc.unpack(rows)):
        return join.grouped()
if __name__=='__main__':collect()
