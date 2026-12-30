"""Recoil answers by two Laurent circles.  Do not re-add already_in_v18."""
import json,time,sys
from collections import defaultdict
from v20rec import read,groups,results,colors
from v20rec_kernel import C,ctx,angles,raw,load

configs=[(20,'0.024',84),(28,'0.014',120)]
def point(n,r,j):
    if j in (0,n//2):return C(r)*(1 if j==0 else -1)
    return C(r)*(C(0,2*j)*C.pi()/n).exp()
def laurent(name,fn,table,configs):
    circles=[]
    for n,r,N in configs:
        tic=time.perf_counter()
        vals=defaultdict(lambda:[0]*7)
        for j in range(n//2+1):
            b=point(n,r,j)
            res=fn(b,table,N)
            xs=[b**k*((1 if j in (0,n//2) else 2)/C(n)) for k in range(6,-1,-1)]
            for z in angles:
                for (i,c),v in res[z].items():
                    a=vals[i,z,colors[c]]
                    for k,x in enumerate(xs):a[k]+=(v*x).real
            if j==0:print(name,'per point',round(time.perf_counter()-tic,2),flush=True)
        circles.append(vals)
        print(name,'circle',n,N,round(time.perf_counter()-tic,2),flush=True)
    low,high=circles
    assert set(low)==set(high)
    out={};detail={};errors={}
    for i,z,c in high:
        row=high[i,z,c]
        detail.setdefault(i,{}).setdefault(z,{})[c]=[v.mid().str(28,radius=False) for v in row]
        err=max(float(abs(x-y)/(1+abs(y)))for x,y in zip(low[i,z,c],row))
        errors[i]=max(errors.get(i,0),err)
    for z in angles:
        out[z]={}
        for c in sorted({c for i,x,c in high if x==z}):
            v=[sum(row[k]for (i,x,t),row in high.items()if x==z and c==t)for k in range(7)]
            out[z][c]=[u.mid().str(28,radius=False) for u in v]
    print(name,'scaled discrepancy',max(errors.values()),flush=True)
    data={'scope':name,'cut':'bare RR, Born, b=-epsilon, raw v20_RR, zero-based indices','indices':list(groups[name]),
          'additive':name!='already_in_v18','powers':list(range(-6,1)),'configs':configs,'values':out,'scaled_by_family':errors,'by_family':detail}
    (results/f'v20rec_{name}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
def run(name):
    ctx.prec=256
    fn=raw
    if name in ('mixed13','joint'):
        from v20rec_triple import triple_raw
        fn=triple_raw
    if name=='two':
        from v20rec_two_kernel import two_raw
        fn=two_raw
    laurent(name,fn,load(name),configs if name!='two' else [(20,'0.024',104),(28,'0.014',146)])
if __name__=='__main__':
    for name in sys.argv[1:]or ['plain','mixed5','already_in_v18']:run(name)
