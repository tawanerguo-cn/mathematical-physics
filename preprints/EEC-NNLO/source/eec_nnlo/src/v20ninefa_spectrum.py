"""GS/SS two-grid scan and independent pole checks. The integration rule is unchanged."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20ninefa import work,path,load
from v20ninefa_nags import spectrum,coeff,table,S
from v20ninefa_middle import middle,compact,method
from fractions import Fraction
import v20nags_soft,v20nags_pole
import numpy as np
import time,sys,json


def probe(z,levels=(0,1)):
    start=time.monotonic()
    frac=Fraction(str(z))
    work.mkdir(exist_ok=True,parents=True)
    for k in levels:
        f=path(z,k,'secondary')
        if f.is_file():continue
        n=(12,17,21)[k]
        angles=(2,2,2,2)
        def val(gs,j,op):
            return op(gs,j,n,powers=angles,z=frac)[1:]
        est=method(coeff)
        a=sum(val(True,j,est)for j in range(3))
        others=sum(val(False,j,est)for j in range(2))
        b=others+val(False,2,method(middle))
        extra=others+val(False,2,est)
        ssref=v20nags_soft.residue((32,48,64)[k],2,float(z))
        gsref=v20nags_pole.numeric((48,64,80)[k],3,frac)
        d=dict(z=z,n=n,GS=a.tolist(),SS=b.tolist(),middle_alt=extra.tolist(),
               GS_pole_error=a[0]-gsref,SS_pole_error=b[0]-ssref,
               middle_alt_difference=(extra-b).tolist())
        if frac.denominator<=4:
            ref=S.spectrum(frac,n)
            d['ref']={p:v.tolist()for p,v in ref.items()}
            d['diff']={p:(v-ref[p]).tolist()for p,v in [('GS',a),('SS',b)]}
        d['elapsed']=time.monotonic()-start
        print(z,k,round(d['elapsed'],1),'GS',a,'SS',b,'refs',gsref,ssref,'alt',extra,'diff',d.get('diff'),usage(),flush=True)
        f.write_text(json.dumps(d,default=float,indent=1,allow_nan=False)+'\n',encoding='utf8')
    table.cache_clear()
    compact.cache_clear()


if __name__=='__main__':
    for z in map(float,sys.argv[2:]):probe(z,tuple(map(int,sys.argv[1])))
