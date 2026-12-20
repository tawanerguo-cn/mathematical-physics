"""Restore both three-parton projections through b^0, separately before matching."""
from v20hardpole_build import fold,hb,op,reduce,ROOT
import time,json,gzip
FILE=ROOT/'results/v20vvrest_gpl.json.gz'
def make():
    start=time.time()
    parts=hb.entries();hs=hb.hard_series()
    source={}
    for kind in ('rv3','rr3'):
        pol=hb.expand(parts[kind],hs)
        for n,row in enumerate(pol):
            for c,vals in fold(row,n).items():
                if vals:source[kind,n-4,c]=vals
    basis,index=hb.basis_for(source)
    co={};rows=[]
    for key,t in sorted(source.items()):
        reduced=reduce.summarize_terms(t,index,basis['edges'])
        records=reduce.records(reduced,co)
        rows.append([*key,records])
        if key[1]==0:print(*key,len(t),len(co),round(time.time()-start,3),flush=True)
    data=dict(scope='CDR, b=-eps, Born dz. Independent rv3 and rr3 local projection operators, before matching.',
              sources={hb.SRC.name:hb.sha(hb.SRC)},powers=list(range(-4,1)),colors=list(op.COLS),
              rows=rows,coefficients=list(co),ratios=op.RATIOS,operator=basis)
    FILE.write_bytes(gzip.compress(json.dumps(data,default=int,separators=(',',':')).encode(),mtime=0))
    print(len(rows),len(co),len(index),FILE.stat().st_size,time.time()-start)
if __name__=='__main__':make()
