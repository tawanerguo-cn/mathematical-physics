"""Full Laurent contours and an inclusive first-moment test for mask 7^2."""
from v20rb7_solve import *
from v20master_rr import collect,evaluate
import json
from v20cl_run import circle,dump

def values(b,tab,angles,N):
    h=1+b
    out=defaultdict(lambda:defaultdict(dict))
    entries=tab[1]
    ans=transfer(h,tab[0],N,angles,shift=half**(N//2))
    for (i,c),v in ans.items():
        for z,q in v.items():out[entries[i]][z][c]=q
    return out

def moment(tab,T):
    ctx.prec=300
    h=C('1.043')
    ref=evaluate(collect(T),h-1,164)
    lim=limits(tab)
    base=master(h,lim,172)
    offset,G=weights(tab,h,lim,base)
    out=[]
    for n,delta in [(208,'1e-10'),(252,'1e-14')]:
        ans=outer(base,G,offset,h,n,('0.5','M1'),delta)
        assert set(ans)==set(ref)
        err={str(k):float(abs(v['M1']/ref[k][1]-1))for k,v in ans.items()}
        out.append(dict(n=n,shift=delta,max_relative=max(err.values()),relative=err))
        print('moments',n,err,flush=True)
    return out

def filename(tag):
    return root/'results'/('v20rb7'+('_'+tag if tag else '')+'.json')

def save(tag,data):
    filename(tag).write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')

def run(actions):
    T=data()
    if any(a!='join'for a in actions):
        start=time.monotonic()
        tab=compile_table(T)
        print('compile',len(tab),time.monotonic()-start,flush=True)
    settings=[(12,'.022',96),(18,'.015',126)]
    for a in actions:
        if a=='moment':
            save('moment',moment(tab,T))
        elif a in ('0','1'):
            ans=circle((tab,{i:e for i,e,t in T}),*settings[int(a)],which=['0.5'],evaluate=values)
            save(a,dump(ans))
        elif a=='join':
            ctx.prec=180
            low,high,checks=[json.loads(filename(t).read_text(encoding='utf-8'))for t in ['0','1','moment']]
            err={e:max(float(abs(C(v)-C(u))/(1+abs(C(v))))for c,L in row['0.5'].items()
                       for v,u in zip(L,low[e]['0.5'][c]))for e,row in high.items()}
            obj=dict(scope='Bare RR. Measured pair inside squared three-body mass 7. Centre angle only.',
                    ids=[i for i,e,t in T],masks=[e for i,e,t in T],records=sum(len(t)for i,e,t in T),
                    b='-epsilon',powers=list(range(-6,1)),settings=settings,
                    scaled_shift=max(err.values()),shape_errors=err,M1_checks_b043=checks,
                    values=high.pop('sum'),shapes=high)
            print('combined',obj['scaled_shift'],obj['values'],flush=True)
            save('',obj)
        else:raise ValueError(a)

if __name__=='__main__':
    import sys
    run(sys.argv[1:]or ['moment','0','1','join'])
