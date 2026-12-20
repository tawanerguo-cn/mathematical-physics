"""Single-core Laurent extractions and independent inclusive checks for the remaining quartet families."""
from v20rb9 import *
from v20cl_run import circle,dump
from v20master_rr import collect,evaluate
import json

def run(T,compile_fn,transfer,label,configs=((14,'.022',82),(20,'.015',108)),checks=((94,'1e-10'),(144,'1e-16')),prefix='v20rb9'):
    start=monotonic()
    table=compile_fn(T)
    masks={i:e for i,e,t in T}
    def project(b,tab,angles,N):
        V=transfer(1+b,tab,N,angles)
        S=defaultdict(lambda:defaultdict(dict))
        for (i,c),v in V.items():
            for z,q in v.items():S[masks[i]][z][c]=q
        return S
    ctx.prec=400
    h=C('1.043')
    ref=evaluate(collect(T),h-1,140)
    check=[]
    for N,shift in checks:
        vals=transfer(h,table,N,('0.5','M1'),shift)
        assert set(vals)==set(ref)
        rel={str(i)+'_'+c:float(abs(y['M1']/ref[i,c][1]-1))for (i,c),y in vals.items()}
        check.append(dict(N=N,shift=shift,M1_relative=rel))
        print(N,max(rel.values()),monotonic()-start,flush=True)
    assert max(rel.values())<1.e-10
    a,d=[circle(table,*cfg,which=['0.5'],evaluate=project)for cfg in configs]
    err={e:max(float(abs(v-u)/(1+abs(v)))for z,D in S.items()for c,L in D.items()for v,u in zip(L,a[e][z][c]))for e,S in d.items()}
    values=dump(d)
    out=dict(scope='Bare RR 1+4, centre angle z=1/2, no other cuts.',ids=list(masks),masks=list(masks.values()),
             records=sum(len(t)for i,e,t in T),b='-epsilon',powers=list(range(-6,1)),settings=configs,
             scaled_shift=err,M1_checks_b043=check,values=values.pop('sum'),shapes=values)
    print(err,out['values'],monotonic()-start,flush=True)
    (root/f'results/{prefix}_{label}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    if '--one' in sys.argv:
        from v20rb9_one import compile1,transfer1
        run(data((504,539)),compile1,transfer1,'one')
    elif '--439' in sys.argv:
        from v20rb9_439 import compile439,transfer439
        run(data((439,)),compile439,transfer439,'439',configs=((14,'.022',108),(20,'.015',138)))
    elif '--253' in sys.argv:
        from v20rb9_diag import compile_diag,transfer253
        run(data((253,)),compile_diag,transfer253,'253',configs=((14,'.022',201),(20,'.015',250)),
            checks=((201,'1e-11'),(250,'1e-16')))
    elif '--257' in sys.argv:
        from v20rb9_diag import compile_diag,transfer257
        run(data((257,)),compile_diag,transfer257,'257',configs=((14,'.022',162),(20,'.015',205)),
            checks=((162,'1e-11'),(205,'1e-16')))
    elif '--448' in sys.argv:
        from v20rb9_pair import compile_pair,transfer_pair
        run(data((448,)),compile_pair,transfer_pair,'448',configs=((12,'.009',176),(16,'.006',212)),
            checks=((176,'1e-11'),(212,'1e-16')))
    else:run(data(),compile0,transfer0,'mass')
