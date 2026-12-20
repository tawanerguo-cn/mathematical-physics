"""Point and C moments of the opposite-edge RR cut at raw index 189."""
from v20master_anti import inputs,compile_table,grouped,half,C,R,B,ctx,root,defaultdict
from v20cl_four import core
from v20cl_run import circle,dump,angles
import json

def evaluate(b,tab,which,N):
    h=1+b
    Y=core(h,N)
    J=grouped(tab,h)
    W=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (t,u,al,s,inv,basis),row in J.items():
        assert not basis
        for j in (0,1):
            for key,v in row.items():
                W[-t-j,u,al,s,inv][key]+=(-1)**j*v
    pref=((-3*R.const_euler()*b).exp()*B(h,h)*(2*h+1).gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for key,terms in W.items():
        w,sys=Y(*key)
        fixed=[s for s in which if s not in ('M0','M1','C_parameter')]
        values={z:v*C(z)**(2*h-3)*(C(z)*(1-C(z)))**b for z,v in sys.values(fixed,N).items()}
        if 'C_parameter' in which:
            values['C_parameter']=6*sys.beta(3*h-2,h+1,N+25)
        for j in range(2):
            if 'M'+str(j) in which:
                small=half**(N*3//5)
                values['M'+str(j)]=sys.beta(3*h-3+j+small,h+small,N+20)
        for z,v in values.items():
            for (idx,c),fac in terms.items():
                assert idx==189
                out[z][c]+=pref*w*v*fac
    return {(5,5,10,10,15,15):out}

def run():
    T=[row for row in inputs() if row[0]==189]
    tab=compile_table(T)
    settings=[(14,'.022',76),(20,'.015',100)]
    a,d=[circle(tab,*config,which=angles,evaluate=evaluate) for config in settings]
    err=max(float(abs(v-u)/(1+abs(v)))for z,D in d['sum'].items()for c,L in D.items()
            for v,u in zip(L,a['sum'][z][c]))
    ctx.prec=236
    b=C('.043')
    from v20master_rr import evaluate as inclusive, collect
    ref=inclusive(collect(T),b,95)
    test=evaluate(b,tab,['M0','M1'],100)[T[0][1]]
    check=max(float(abs(test['M'+str(j)][c]/a-1)) for (idx,c),r in ref.items()for j,a in enumerate(r))
    obj=dict(scope='Bare RR, single unpinched 1+4 shape 189. Both detectors in quartet, no overlap with the 11 shapes of v20cl_four.',
             id=189,masks=T[0][1],records=len(T[0][-1]),b='-epsilon',powers=list(range(-6,1)),
             settings=settings,scaled_shift=err,independent_relative_b043=check,values=dump(d)['sum'])
    print(err,check,obj['values']['0.5'])
    (root/'results/v20master_anti.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':
    run()
