"""Numerical transport of the alternative cluster-first kernel for all C=7 rows."""
from v20rfsquare_control import reference,functions,factor,C,mp
from v20rfsquare_gen import *
from v20rfsquare import results,groups
from flint import ctx
from time import perf_counter
import json

def run():
    ctx.prec=340;mp.dps=72
    b=Q(1,3)+Q(1,10**18)
    R=Reduce(point=b)
    rows=seeds(1);F=functions(C(b),250)
    file=results/'v20rfsquare_N1_c7.json'
    out=json.loads(file.read_text(encoding='utf8'))['projections']if file.exists()else []
    seen={(t['i'],t['c'])for t in out}
    tic=perf_counter()
    for i,I,J,T in groups(1):
        if I[0]!=7:continue
        for c in sorted(set(w[0]for w in T)):
            if (i,c)in seen:continue
            U=[w for w in T if w[0]==c]
            direct=reference(I,J,U)
            print('ref',i,c,len(U),round(perf_counter()-tic,2),flush=True)
            P=at(1,I,J,c,R,rows)
            near=sum(C(v)*F[7][a,0]*F[0][h][l,0]for (a,h,l),v in P.items())*factor(7,C(b))/C(b)
            val=mp.mpf(near.real.mid().str(52,radius=False))
            err=abs(val-direct)/(1+abs(direct))
            out.append(dict(i=i,c=c,count=len(U),direct=str(direct),nearby=str(val),error=float(err)))
            print('check',i,c,float(err),round(perf_counter()-tic,2),flush=True)
            data=dict(count=sum(x['count']for x in out),projection_count=len(out),worst=max(x['error']for x in out),
                      b_direct='1/3',b_near='1/3 + 10^-18',projections=out)
            temp=file.with_suffix('.new')
            temp.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
            temp.replace(file)
    assert sum(x['count']for x in out)==62000 and max(x['error']for x in out)<1e-12
if __name__=='__main__':run()

