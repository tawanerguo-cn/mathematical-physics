"""Two exact SS spin projections provide the real kernel at arbitrary open angle."""
from v20ab_ssbasis import extract,R,g,r,t,l,ROOT
from v20ab_sslong import longitudinal
from v20ab_allps import parse,target
from v20ab_odds import lift
import numpy as np
import json,sys,time,math
from functools import lru_cache
from io import StringIO
from contextlib import redirect_stdout
RAW=ROOT/'build/v20ab_ssraw'
def store():
    RAW.mkdir(exist_ok=True,parents=True)
    for k,fn in [('half',extract),('long',longitudinal)]:
        dest=RAW/(k+'.json')
        if dest.exists():continue
        with redirect_stdout(StringIO()):out=fn()
        data={key:dict(den=d,Q=q,p=[[*map(int,v),int(c)] for v,c in f.terms()]) for key,(f,d,q) in out.items()}
        dest.write_text(json.dumps(data,separators=(',',':')),encoding='utf-8')
@lru_cache(1)
def projections():
    store()
    def load(s):
        data=json.loads((RAW/(s+'.json')).read_text(encoding='utf-8'))
        for item in data.values():
            item['p']=R.from_dict({tuple(a[:4]):a[-1] for a in item['p']})
        return data
    return load('half'),load('long')
def mapped(p,P,Q):
    ds=tuple(map(int,p.degrees()))
    n=ds[0]
    rows=[{} for _ in range(n+1)]
    for v,c in p.terms():rows[int(v[0])][(0,)+v[1:]]=c
    num=P*g*(1-g);den=Q-P+P*g
    out=0;d=1
    for row in reversed(rows):
        out=out*num+R.from_dict(row)*d
        d*=den
    val,sh=lift(out,14,Q**n if Q>10000 else 1)
    assert sh[1:]==ds[1:]
    return val,ds
def make(z):
    dest=target(z)
    file=dest/'ss.json'
    if file.exists():return
    f=parse(z);P,Q=f.numerator,f.denominator
    half,lon=projections()
    meta={};data={}
    for k,a in half.items():
        b=lon[k]
        n={**b['den'],'d':4}
        assert n==a['den']
        m=math.lcm(a['Q'],b['Q'])
        p=a['p']*((Q-P)*(m//a['Q']))+b['p']*(1-g)**2*((2*P-Q)*(m//b['Q']))
        buf,ds=mapped(p,P,Q)
        meta[k]=dict(den=n,Q=m*P,generators=ds)
        I=np.array(np.nonzero(buf),np.int32)
        data[k]=np.column_stack([I.T,buf[tuple(I)]])
    np.savez_compressed(dest/'ss.npz',**data)
    file.write_text(json.dumps(meta,separators=(',',':')),encoding='utf-8')
@lru_cache(1)
def tables(z):
    make(z)
    dest=target(z)
    with np.load(dest/'ss.npz') as f:
        return json.loads((dest/'ss.json').read_text(encoding='utf-8')),{k:v for k,v in f.items()}
def reverse(tab,ds,bits):
    v=tab.copy()
    for i,w in enumerate(bits,1):
        if w:v[:,i]=ds[i]-v[:,i]
    return v
if __name__=='__main__':
    for z in sys.argv[1:]:
        st=time.time();make(z)
        print(z,round(time.time()-st,2),flush=True)
