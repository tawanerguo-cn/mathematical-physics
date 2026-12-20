"""Open-angle building blocks for FAf. PS is the unresolved precision limiter."""
from pathlib import Path
from fractions import Fraction
import json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def blocks(z,level=0,ps=True):
    import v20na_ppsum as pp,v20napg_sum as pg
    import v20nasoft as s,v20nasoft_v as sv
    import v20na_refine as psr
    start=time.time()
    z=float(z)
    np0,npg,ns,nps=[(15,13,18,7),(23,19,24,10),(30,23,30,12)][level]
    d=dict(z=z,level=level)
    soft=s.evaluate(z,ns,3)
    soft['PS']=sv.evaluate(z,ns,3).tolist()
    d['S']={k:soft[k]for k in ['PP','PS','SS']}
    d['PP']=pp.evaluate(z,np0,scale=1.2)['total']
    d['PG']=pg.evaluate(z,npg,scale=1.16,quad=False)['total']
    d['order']=dict(PP=np0,PG=npg,S=ns)
    print(z,level,'seconds',time.time()-start,'PG',d['PG'],'PP',d['PP'],flush=True)
    if ps:
        d['PS']=psr.evaluate(z,nps,nps,nps,nps+2,outer=13+level,low=.0035,high=.036)
        print(z,level,'PS',d['PS'],flush=True)
    d['seconds']=time.time()-start
    return d
def store(z,k):
    x=Fraction(str(z))
    file=ROOT/f'results/v20na_z{x.numerator}_{x.denominator}_{k}.json'
    if k=='alt':
        from v20na_refine import evaluate
        v=evaluate(float(x),10,12,12,14,qt=(-2,-1),lp=-4,low=.0032,high=.020,outer=15,op=1.3)
    else:v=blocks(x,int(k))
    file.write_text(json.dumps(v,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':
 for op in sys.argv[1:]:
    z,k=op.split(':');store(z,k)
