"""Exact polynomial interpolation of all mixed angular rational numerators in z.

Each stored row is (g_power, W_power, t_power, lambda_power, c0,...,c6).
The coefficient is (c0+c1*z+...+c6*z**6)/Q. The detector W is substituted
only after this polynomial has been specialized. No numerical interpolation.
"""
from v20ab_paramproof import angles,directory,interpolation,R,ROOT
from v20ab_allps import parse
import json,math,gzip,sys,time
from collections import defaultdict
from functools import lru_cache
DEST=ROOT/'data/v20ab_spin6.json.gz'
def entry(key):
    src=[]
    den=None
    for z,(q,P) in zip(angles,interpolation()):
        row=json.loads((directory(z)/(key+'.json')).read_text(encoding='utf-8'))
        if den is None:den=row['den']
        else:assert row['den']==den
        # L_z(W+U) at W=0 gives the ordinary angle interpolation coefficients.
        p=R.from_dict({tuple(a[:4]):a[4] for a in row['p']})
        src.append((p,row['Q']*q,[int(v(0,0,0,0)) for v in P]))
    Q=math.lcm(*(q for p,q,t in src))
    coeff=[sum(p*((Q//q)*v[j]) for p,q,v in src) for j in range(7)]
    gcd=math.gcd(Q,*(int(v.content()) for v in coeff))
    terms=defaultdict(lambda:[0]*7)
    for j,v in enumerate(coeff):
        for m,c in v.terms():terms[tuple(map(int,m))][j]=int(c)//gcd
    return dict(Q=Q//gcd,den=den,p=[[*k,*v] for k,v in sorted(terms.items(),reverse=True)])
def specialize(row,z):
    f=parse(z);P,Q=f.numerator,f.denominator
    h=[P**j*Q**(6-j) for j in range(7)]
    terms=[]
    for a in row['p']:
        x=sum(i*b for i,b in zip(h,a[4:]))
        if x:terms.append([*a[:4],x])
    return dict(Q=row['Q']*Q**6,den=row['den'],p=terms)
def stream(z=None):
    with gzip.open(DEST,'rt',encoding='utf-8') as f:
        for line in f:
            k,d=json.loads(line)
            yield k,d if z is None else specialize(d,z)
def verified(key,row,z):
    test=specialize(row,z)
    ref=json.loads((directory(z)/(key+'.json')).read_text(encoding='utf-8'))
    assert test['den']==ref['den'] and len(test['p'])==len(ref['p'])
    check=all(a[:4]==b[:4] and a[4]*ref['Q']==b[4]*test['Q'] for a,b in zip(test['p'],ref['p']))
    if not check:
        x=R.from_dict({tuple(a[:4]):a[4] for a in test['p']})
        y=R.from_dict({tuple(a[:4]):a[4] for a in ref['p']})
        assert x*ref['Q']==y*test['Q']
    return len(ref['p'])
def build():
    meta=json.loads((directory(.25)/'ps.json').read_text(encoding='utf-8'))
    records=[]
    st=time.time()
    with gzip.GzipFile(filename=DEST,mode='wb',compresslevel=4,mtime=0) as f:
        for key in sorted(meta):
            out=entry(key)
            counts=[verified(key,out,z) for z in (.01,.99)]
            records.append(dict(name=key,terms=len(out['p']),Z_degree=max(j for j in range(7) if any(r[4+j] for r in out['p'])),
                                Q=out['Q'],held_out_terms=counts))
            f.write((json.dumps([key,out],separators=(',',':'))+'\n').encode('utf-8'))
            print(key,len(out['p']),counts,round(time.time()-st,2),flush=True)
    data=dict(interpolation_z=angles,independent_z=[.01,.99],verified_by_integer_cross_product=True,
              input_columns=records,compressed_size=DEST.stat().st_size)
    (ROOT/'results/v20ab_spin6.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    return data
if __name__=='__main__':build()
