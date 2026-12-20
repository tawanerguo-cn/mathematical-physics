"""Exact matched H3 and separate rr3 and rv3 (all b powers, no four-body insertion).

Layers VV, rr3, rv3 and H3 share the coefficient API. H3 exists only at b^0.
"""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from flint import fmpq_poly as P, fmpq as Q, fmpz_poly as ZP,fmpz
from time import perf_counter
import gzip,json
import numpy as np
import v20vseries as s
from v20vseries import RES,POWERS,COLORS,BASIS
EXTRA=('rr3','rv3','H3')
WORDS=RES/'v20vseries_match_words.json.gz'
CACHE=RES/'v20vseries_match_exact.json.gz'
INPUT=['v20vv_gpl.json.gz','v20vvrest_gpl.json.gz','v20hard_gpl.json.gz','amplitude_angle.json']

def project(data,layer):
    import v20vseries_build as b
    ref=b.vv.archive()
    bases=data['bases']if layer=='H3'else {'operator':data['operator']}
    perm={}
    for label,d in bases.items():
        orig=ref['bases'][label]
        ids=[orig['basis'].index(w)for w in d['basis']]
        assert {(ids[i],ids[j],k,c)for i,j,k,c in d['edges']}=={
               (i,j,k,c)for i,j,k,c in orig['edges']if i in ids}
        perm[label]=ids
    @lru_cache(None)
    def rational(j):
        e,n,r,i=data['coefficients'][j]
        m=b.mon(*e)/Q(n)
        return P(r)*m,P(i)*m
    rows=[]
    for tag,n,c,row in data['rows']:
        if layer!='H3'and tag!=layer:continue
        kind=tag if layer=='H3'else 'operator'
        rows.append((kind,n,c,[[(perm[kind][i],k,l,j)for i,k,l,j in items]for items in row]))
    t=b.reduce(True,rows,rational)
    assert all(isinstance(j,int)and 0<=j<=3 for row in t.values()for w,j in row)
    return t
def make_words():
    a=json.loads(gzip.decompress((RES/'v20vvrest_gpl.json.gz').read_bytes()))
    h=json.loads(gzip.decompress((RES/'v20hard_gpl.json.gz').read_bytes()))
    parts={}
    for name in EXTRA:
        parts[name]=project(h if name=='H3'else a,name)
        print('projected',name,len(parts[name]),flush=True)
    # Independent H3 input; check closure for every real letter word prior to evaluation.
    net=defaultdict(P)
    for name,d in parts.items():
        for (n,c),row in d.items():
            for (w,j),p in row.items():net[n,c,w,j]+=p*(-1 if name=='H3'else 1)
    for (n,c),rows in s.archive().items():
        for w,j,p in rows:net[n,c,w,j]+=p
    assert not any(net.values())
    print('word closure',len(net),flush=True)
    rows={name:[[b,c,[[list(w),j,[str(x)for x in p.coeffs()]]for (w,j),p in sorted(row.items())]]
                for (b,c),row in sorted(t.items())]for name,t in parts.items()}
    data=dict(closure=len(net),sha256={f:sha256((RES/f).read_bytes()).hexdigest()for f in INPUT},words=rows)
    WORDS.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    archive.cache_clear()

@lru_cache(None)
def archive(layer):
    if layer=='VV':return s.archive()
    if layer not in EXTRA:raise ValueError(layer)
    data=json.loads(gzip.decompress(WORDS.read_bytes()))
    assert all(sha256((RES/f).read_bytes()).hexdigest()==h for f,h in data['sha256'].items())
    return {(b,c):[(tuple(w),j,P([Q(x)for x in coeff]))for w,j,coeff in row]
              for b,c,row in data['words'][layer]}
def generate(layer,nmax,coordinate='z'):
    return s.convert(s.numerator(nmax,archive(layer)),nmax,coordinate)
def save(nmax=192):
    start=perf_counter()
    tabs={}
    for name in EXTRA:
        num=s.numerator(nmax,archive(name))
        tabs[name]={}
        for coord in ('z','x'):
            d=s.convert(num,nmax,coord)
            tabs[name][coord]=[[*k,str(p.denom()),[str(i)for i in p.numer().coeffs()]]for k,p in sorted(d.items())]
            print(name,coord,len(d),round(perf_counter()-start,1),flush=True)
    info=dict(scope='rr3 and rv3 are separate integrated three-leg projections incl. b^-4. H3=VV+rr3+rv3. No H4/H5. Same coordinates and coefficient layout as v20vseries_exact.',
              nmax=nmax,basis=BASIS,powers=POWERS,colors=COLORS,sha256=sha256(WORDS.read_bytes()).hexdigest(),tables=tabs)
    CACHE.write_bytes(gzip.compress(json.dumps(info,separators=(',',':')).encode(),compresslevel=4,mtime=0))
    _saved.cache_clear()
    print('bytes',CACHE.stat().st_size,flush=True)
@lru_cache(6)
def _saved(layer,coord):
    info=json.loads(gzip.decompress(CACHE.read_bytes()))
    assert sha256(WORDS.read_bytes()).hexdigest()==info['sha256']
    return info['nmax'],{(b,c,k,j):P(ZP([int(u)for u in a]),fmpz(d))
                     for b,c,k,j,d,a in info['tables'][layer][coord]}
def table(layer,nmax=192,coordinate='z'):
    if layer=='VV':return s.table(nmax,coordinate)
    if layer not in EXTRA or nmax< -1 or coordinate not in ('z','x'):raise ValueError
    if CACHE.exists():
        N,r=_saved(layer,coordinate)
        if N>=nmax:return {k:p.truncate(nmax+2)for k,p in r.items()}
    return generate(layer,nmax,coordinate)

def coefficient(layer,n,b_power=None,color=None,log_power=None,coordinate='z'):
    if not isinstance(n,int)or n< -1:raise ValueError('integer n >= -1 required')
    a=np.full((5,7,5,4),Q(0),dtype=object)
    for (b,c,k,j),p in table(layer,n,coordinate).items():a[b+4,COLORS.index(c),k,j]=p[n+1]
    return a[tuple(slice(None)if v is None else axis.index(v)for v,axis in
                   zip((b_power,color,log_power),(POWERS,COLORS,tuple(range(5)))))]
def iterate(layer,z,b_power,nmax=192,coordinate='z',digits=40):
    return s.iterate(z,b_power,nmax,coordinate,digits,rows=table(layer,nmax,coordinate))
def sum_row(layer,z,b_power,nmax=192,coordinate='z',digits=40):
    return s.sum_row(z,b_power,nmax,coordinate,digits,rows=table(layer,nmax,coordinate))
def evaluate(layer,z,nmax=192,coordinate='z',digits=40):
    return s.evaluate_rows(table(layer,nmax,coordinate),z,nmax,coordinate,digits)
@lru_cache(None)
def majorants(layer):return s.row_norms(archive(layer))
def enclose(layer,z,nmax=192,coordinate='z',digits=60,details=False):
    return s.enclose(z,nmax,coordinate,digits,details,rows=table(layer,nmax,coordinate),
                     majorants=majorants(layer))
if __name__=='__main__':
    make_words()
    save()
