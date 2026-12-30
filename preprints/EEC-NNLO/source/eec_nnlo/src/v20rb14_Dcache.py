"""Exact table cache and bounded probes. All source columns are rational polynomials."""
from v20rb14_Drun import *
from v20rb14_Dprobe import sample
import gzip,json
from pathlib import Path

def prepared(T,verbose=False):
    (info,top,E,Y),rows=prepareD(T,verbose)
    *meta,W,F,R=pre(None,verbose,rows)
    return (info,top,meta),(E,Y,W,F,R)

def save(key,T,prepare=None):
    dest=root/f'build/v20rb14/{key}.gz'
    if dest.exists():return
    st=time.monotonic()
    (info,top,meta),tabs=prepared(T,True) if prepare is None else prepare(T,key)
    dest.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(dest.with_suffix('.part'),'wt',encoding='utf8',compresslevel=2)as f:
        print(json.dumps([info,top,meta]),file=f)
        for j,tab in enumerate(tabs):
            for q,v in tab.items():
                print(json.dumps([j,q,[[int(a),int(b),int(c),int(w.p),int(w.q)]for (a,b,c),w in v.terms()]],separators=(',',':')),file=f)
    dest.with_suffix('.part').replace(dest)
    print('save',key,dest.stat().st_size,time.monotonic()-st,flush=True)

def cached(key):
    ctx.prec=1152
    tabs=[{}for i in range(5)]
    with gzip.open(root/f'build/v20rb14/{key}.gz','rt',encoding='utf8')as f:
        info,top,meta=json.loads(next(f))
        for row in f:
            j,q,t=json.loads(row)
            u=defaultdict(lambda:defaultdict(dict))
            for a,b,c,r,d in t:u[c][b][a]=Q(r,d)
            tabs[j][tuple(q)]={c:{b:AP([z.get(i,0)for i in range(max(z)+1)])for b,z in v.items()}for c,v in u.items()}
    E,Y,W,F,R=tabs
    return info,top,E,Y,(*meta,W,F,R)

if __name__=='__main__':
    import sys
    i,n=map(int,sys.argv[1:3])
    key=f'Dp{i}_{n}'
    T=sample(i,n)
    save(key,T)
    tab=cached(key)
    h0=C('1.043')
    ref=evaluate(collect(T),h0-1,154)
    for n in map(int,sys.argv[3:]):
        vals=transferD(h0,tab,n,('0.5','M1'),'1e-17',True)
        for k,v in vals.items():print('REF',n,k,v['0.5'].str(18),(v['M1']/ref[k][1]-1).str(14),flush=True)

