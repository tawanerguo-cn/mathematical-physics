"""Exact all-z pole orders from seven spin projections.

For a simultaneous w,v -> 0 ray one must Taylor-expand the detector angle
about W, since W-z has nonzero weight. Seven raw support checks alone are
insufficient at this corner. This module checks that additional polynomial jet.
"""
from fractions import Fraction
import math,json,sys,time
from v20ab_allps import target,ROOT,R,g,r,t,l,prepare
from v20ab_psfan import weights
from v20ab_pssum import atlas
from v20ab_psangles import verify_support
from v20ab_psorders import tables as half_tables
import numpy as np
angles=(.05,.1,.25,.5,.75,.9,.95)
def directory(z):
    if z==.5 and (ROOT/'build/v20ab_pspol/gpct.json').is_file():return ROOT/'build/v20ab_pspol'
    dest=target(z)
    if not (dest/'gpmeta.json').is_file():prepare(z)
    return dest
def prepare_proof():
    from v20ab_odds import make
    for z in angles:
        p=directory(z)
        if p.name!='v20ab_pspol':make(z,force=True,spin6=False)
def needed():
    meta=json.loads((target(.25)/'ps.json').read_text(encoding='utf-8'))
    out={}
    for e in atlas():
        b=e['bits'];atoms,_,_,extra,pre=weights(tuple(b))
        for m,old in zip(e['M'],e['orders']):
            ray=tuple(y*(1-2*x) for x,y in zip(b,m))
            for k,d in meta.items():
                loss=sum(atoms[k[:2]+s if s in ('E','V','md','me') else s].val(m)*q for s,q in d['den'].items())
                if k in extra:loss+=extra[k].val(m)
                n=loss-pre.val(m)-sum(m)+1+min(0,min(old.values()))
                if n>0:
                    a=out.setdefault(k,{})
                    a[ray]=max(a.get(ray,0),n)
    return out
def interpolation():
    P=[]
    vs=[Fraction(str(y)) for y in angles]
    for z in vs:
        co=[Fraction(1)]
        for x in vs:
            if x==z:continue
            v=[0]*(len(co)+1)
            for j,a in enumerate(co):
                v[j]-=x*a/(z-x)
                v[j+1]+=a/(z-x)
            co=v
        q=math.lcm(*(u.denominator for u in co))
        p=[sum(int(co[i]*q)*math.comb(i,j)*r**(i-j) for i in range(j,7)) for j in range(7)]
        P.append((q,p))
    return P
def exact_inputs(key,degree):
    data=[]
    den=None
    for z,(q,P) in zip(angles,interpolation()):
        d=json.loads((directory(z)/(key+'.json')).read_text(encoding='utf-8'))
        if den is None:den=d['den']
        else:assert den==d['den']
        coeff=R.from_dict({tuple(a[:4]):a[4] for a in d['p'] if 2*a[0]<degree})
        data.append((q*d['Q'],P,coeff))
    return data,den
def jet(key,required):
    rules={a:b for a,b in required.items() if a[:2]==(1,1)}
    n=max(rules.values())
    data,den=exact_inputs(key,n)
    Q=math.lcm(*(q for q,_,_ in data))
    out=[]
    for j in range(min(7,n)):
        v=sum(p*P[j]*(Q//q) for q,P,p in data)
        for ray,need in rules.items():
            if j>=need:continue
            assert ray[:2]==(1,1)
            if not v:order=None
            else:
                if min(ray[2:])<0:w=v.compose(g,r,1-t if ray[2]<0 else t,1-l if ray[3]<0 else l)
                else:w=v
                order=j+min(2*int(a[0])+abs(ray[2])*int(a[2])+abs(ray[3])*int(a[3]) for a in w.monoms())
                assert order>=need,(key,j,ray,need,order)
            out.append(dict(u=j,ray=ray,need=need,order=order))
    return out
def run():
    st=time.time()
    rules=needed()
    d=dict(angles=angles,basis={},direct={},critical={})
    for z in angles:
        if z!=.5 or not (ROOT/'build/v20ab_pspol/gpct_meta.json').is_file():d['direct'][str(z)]=verify_support(z)
        else:
            ref=json.loads((target(.25)/'ps.json').read_text(encoding='utf-8'))
            for k,v in half_tables().items():
                assert ref[k]['den']==v['den'] and list(ref[k]['odds'])==list(v['odds'])
            d['direct'][str(z)]='results/v20ab_psorders.json'
        print(z,d['direct'][str(z)],flush=True)
    for key,terms in rules.items():
        d['basis'][key]=[dict(ray=k,need=v) for k,v in terms.items()]
        if any(a[:2]==(1,1) for a in terms):d['critical'][key]=jet(key,terms)
        print(key,round(time.time()-st,2),flush=True)
    d['seconds']=time.time()-st
    (ROOT/'results/v20ab_paramproof.json').write_text(json.dumps(d,separators=(',',':'))+'\n',encoding='utf-8')
    return d
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare_proof()
    run()
