"""Keep the two high-order directions of the back-to-back radial charts.
Subdivide the evaluation grid into disjoint partial contractions, without
dropping angular resolution to meet memory limits.
"""
from v20ab_reangle import *
def solve(z):
    schedule={
     .95:{5:([24,34,28,33],[1.61,5.45,1.85,2.25])},
     .99:{
      1:([32,41,21,35],[2.3,11.,1.5,3.4]),
      5:([28,42,29,38],[2.45,11.,3.15,3.8]),
      22:([25,38,29,34],[2.25,11.,1.9,3.5]),
      23:([25,34,27,29],[3.,10.,1.7,8.])}}
    rows=[];t=time.time()
    for i,(n,sc) in schedule[z].items():
        v,err=chart(atlas()[i],n,sc,lift=None,embedded=4,z=z)
        rows.append(dict(i=i,n=n,scale=sc,power=[1]*4,lift=None,series=v.tolist(),tail=err[:,-1].tolist()))
        print(z,i,v,err[:,-1],round(time.time()-t,2),flush=True)
    d=dict(charts=rows,seconds=time.time()-t)
    correction(z,'psr',3).write_text(json.dumps(d,separators=(',',':'))+'\n',encoding='utf-8')
    v=combo(z,3)
    print('full',z,v['FFf'],v['pole_error'],flush=True)
    return v
if __name__=='__main__':
    for z in [.99,.95]:solve(z)
