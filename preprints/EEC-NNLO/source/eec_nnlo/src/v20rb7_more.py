"""Shared two-circle and first-moment checks for additional 7/11 quartet sectors."""
from v20rb7_twin import *
from v20master_rr import collect,evaluate
from v20cl_run import circle,dump
import json
import sys

def build(tag,T,tab,solver,actions,settings=((12,'.022',110),(18,'.015',147)),
          check=((165,'1e-10','1e-11'),(210,'1e-15','1e-16')),precision=460):
    def name(s):return root/'results'/('v20rb7_'+tag+s+'.json')
    def save(s,data):name(s).write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    masks={i:e for i,e,t in T}
    def calculate(b,tab,angles,N):
        ctx.prec=max(ctx.prec,precision)
        u,v=('1e-14','1e-15')if N==settings[0][2]else('1e-20','1e-21')
        ans=solver(1+b.mid(),tab,N,angles,u,v)
        out=defaultdict(lambda:defaultdict(dict))
        for (i,c),values in ans.items():
            for z,v in values.items():
                assert v.rad()<R("1e-19")*(1+abs(v.mid())),(b,i,c,v)
                out[masks[i]][z][c]=v
        return out
    for a in actions or ['m','0','1','join']:
        if a=='m':
            ctx.prec=precision
            h=C('1.043')
            ref=evaluate(collect(T),h-1,166)
            checks=[]
            for n,d,r0 in check:
                ans=solver(h,tab,n,('0.5','M1'),d,r0)
                assert set(ans)==set(ref)
                errors={str(k):float(abs(row['M1']/ref[k][1]-1))for k,row in ans.items()}
                checks.append(dict(n=n,delta=d,reg=r0,max_relative=max(errors.values()),relative=errors))
                print('moment',n,max(errors.values()),flush=True)
            save('_moment',checks)
        elif a in ('0','1'):
            ans=circle(tab,*settings[int(a)],which=['0.5'],evaluate=calculate)
            save('_'+a,dump(ans))
        elif a=='join':
            ctx.prec=180
            low,high,checks=[json.loads(name('_'+s).read_text(encoding='utf8'))for s in ('0','1','moment')]
            err={e:max(float(abs(C(v)-C(u))/(1+abs(C(v))))for c,L in row['0.5'].items()
                     for v,u in zip(L,low[e]['0.5'][c]))for e,row in high.items()}
            assert set(high)=={'sum',*(','.join(map(str,e))for i,e,t in T)}
            obj=dict(scope='Bare RR. Masks 7 and/or 11 in a measured quartet. Centre angle only.',
                    ids=list(masks),masks=list(masks.values()),records=sum(len(t)for i,e,t in T),
                    b='-epsilon',powers=list(range(-6,1)),settings=settings,
                    scaled_shift=max(err.values()),shape_errors=err,M1_checks_b043=checks,
                    values=high.pop('sum'),shapes=high)
            print('combined',obj['scaled_shift'],obj['values'],flush=True)
            save('',obj)
        else:raise ValueError(a)

if __name__=='__main__':
    T=inputs()
    build('twin',T,compile2(T),transfer2,sys.argv[1:])
