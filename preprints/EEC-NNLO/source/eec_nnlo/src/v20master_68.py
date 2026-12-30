"""Central-angle Laurent table for the second opposite-edge family."""
from v20master_anti import inputs,compile_table,transfer,root,C,R,ctx
from v20master_rr import collect,evaluate
from v20cl_run import circle,dump
import json

def central(b,tab,angles,N):
    data=transfer(1+b,tab,N,angles)
    out={z:{c:v[z] for (i,c),v in data.items()} for z in angles}
    return {(3,5,10,12,15,15):out}

def run():
    entries=[row for row in inputs() if row[0]==68]
    t=compile_table(entries)
    configs=[(14,'.022',82),(20,'.015',110)]
    angles=['0.5']
    a,d=[circle(t,*cfg,which=angles,evaluate=central) for cfg in configs]
    err=max(float(abs(v-u)/(1+abs(v))) for z,D in d['sum'].items() for c,L in D.items()
            for v,u in zip(L,a['sum'][z][c]))
    ctx.prec=246
    h=C('1.043')
    ref=evaluate(collect(entries),h-1,132)
    checks=[]
    for N,shift in ((108,'1e-11'),(155,'1e-16')):
        W=transfer(h,t,N,('0.5','M1'),shift=shift)
        rel=max(float(abs(v['M1']/ref[k][1]-1))for k,v in W.items())
        checks.append(dict(N=N,shift=shift,M1_relative=rel,FAA=W[68,'FAA']['0.5'].str(23)))
    obj=dict(scope='Bare RR, single 1+4 opposite-edge shape, centre angle only.',
             id=68,masks=entries[0][1],records=len(entries[0][-1]),b='-epsilon',
             powers=list(range(-6,1)),settings=configs,scaled_shift=err,M1_checks_b043=checks,
             values=dump(d)['sum'])
    print(err,checks,obj['values'])
    (root/'results/v20master_68.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':
    run()
