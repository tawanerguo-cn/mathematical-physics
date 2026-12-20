"""Central Laurent coefficients and inclusive validation of 193 and 451."""
from v20master_one import C,R,ctx,transfer,data,compile_one,root,defaultdict
from v20cl_run import circle,dump
from v20master_rr import collect,evaluate
import json

def project(b,tab,angles,N):
    values=transfer(1+b,tab,N,angles)
    e={193:(5,5,10,13,15,15),451:(5,10,13,15,15)}
    out=defaultdict(lambda:defaultdict(dict))
    for (i,c),v in values.items():
        for z,q in v.items():out[e[i]][z][c]=q
    return out

def run():
    T=data()
    tab=compile_one(T)
    configs=[(14,'.022',78),(20,'.015',104)]
    a,d=[circle(tab,*cfg,which=['0.5'],evaluate=project) for cfg in configs]
    err=max(float(abs(v-u)/(1+abs(v))) for e in d for z,D in d[e].items() for c,L in D.items()
            for v,u in zip(L,a[e][z][c]))
    ctx.prec=246
    h=C('1.043')
    ref=evaluate(collect(T),h-1,132)
    checks=[]
    for N,shift in ((88,'1e-10'),(130,'1e-16')):
        V=transfer(h,tab,N,('0.5','M1'),shift=shift)
        rel=max(float(abs(v['M1']/ref[k][1]-1))for k,v in V.items())
        checks.append(dict(N=N,shift=shift,M1_relative=rel))
    values=dump(d)
    record=dict(scope='Bare RR. One three-particle mass and opposite edges in a quartet. Centre angle only.',
                ids=[t[0] for t in T],masks=[t[1] for t in T],records=sum(len(t[-1]) for t in T),
                b='-epsilon',powers=list(range(-6,1)),settings=configs,scaled_shift=err,
                M1_checks_b043=checks,values=values.pop('sum'),shapes=values)
    print(err,checks,record['values'])
    (root/'results/v20master_one.json').write_text(json.dumps(record,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    run()
