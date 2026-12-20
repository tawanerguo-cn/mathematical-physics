"""Independent D=10 box trace quadrature, moments, and Mellin recurrence tests."""
import json
from v20rv_bquad import *
from v20rv_tcheck import direct,independent
def run():
    ctx.prec=325
    data,counts=independent(boxes=True)
    print('terms',len(data),counts,flush=True)
    values={}
    for n in [16,28,40]:
        values[f'direct_{n}']=direct(.5,n,data)
        print(n,values[f'direct_{n}'],flush=True)
    b=C(3)+C('1e-17')
    q=contour(b,180,22,c='13.5',corr=False)
    values['mellin']={c:float((v*(-b).rgamma()).real) for c,v in q.items()}
    values['relative']={c:abs(v/values['direct_40'][c]-1)for c,v in values['mellin'].items()}
    b=C('.018');s=C('.5','.3')
    _,_,rec=params(b)
    x=bases(b,s,140);y=bases(b,s+1,140)
    err=[float(abs(sum(p(s)*v for p,v in zip(row,x))/d(s)/t-1))for (d,row),t in zip(rec,y)]
    fast=fastbases(b,s,185)
    diff=[float(abs(xi/yi-1)) for xi,yi in zip(x,fast)]
    print(values,err,diff,flush=True)
    out=dict(scope='D=10 stripped Gamma(-b), z=1/2, internal 1+3 box rows, includes four vanishing FFf boxes',rows=counts,values=values,recurrence=err,fast_moment=diff)
    (root/'results/v20rv_bcheck.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
def tail():
    ctx.prec=285
    b=C(3)+C('1e-15')
    T,counts=independent(boxes=True)
    ref=direct(.25,30,T)
    q=contour(b,139,18,c='13.5',z='0.25',corr=False)
    rel={c:float(abs(v*(-b).rgamma()/ref[c]-1)) for c,v in q.items()}
    x=contour(C('.024'),149,22,14,limit=24)
    saved=json.loads((root/'results/v20rv_bpoints/n16_r0.024_N108_M15_t10_j0.json').read_text(encoding='utf-8'))['values']
    dev={c:float(abs(v/C(*saved[c])-1))for c,v in x.items()}
    print(rel,dev,flush=True)
    (root/'results/v20rv_btail.json').write_text(json.dumps(dict(D10_quarter_direct=ref,D10_relative=rel,b024_L24_difference=dev),indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    tail() if '--tail' in sys.argv else run()

