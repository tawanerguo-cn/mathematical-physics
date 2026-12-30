"""N=1 cross-check by an independent Schwinger-parameter chart.

No upstream acceptance file is written. Selected individual colour/shape
blocks are mapped to Gaussian precision transfers with the Star chart.
"""
import argparse,json
from collections import defaultdict
import sympy as s
from v20rfseven import Chart,paths,check,Q,Rat,ctx,results
from v20rfseven_rows import read,tag
from v20rfpush import run

ctx.cap=15
ctx.threads=1

def verify(name,show=False):
    primary=json.loads((results/'v20rfbeam_forest.json').read_text(encoding='utf8'))['by_group'][name]
    idx,I,J,p,c=primary['key']
    p=tuple(p);K=tuple(sorted(set(J)))
    t,=[L for i,i0,j0,c0,L in read(tag(p,K),1)
        if i==idx and list(i0)==I and list(j0)==J and c==c0]
    assert len(t)==primary['count']
    data=defaultdict(Rat)
    for j,x,d,n,u,r in t:
        assert not r
        data[tuple(I),tuple(J),tuple(x),tuple(d),0]+=Rat([0]*j+[Q(n,u)])
    chart=Chart(p,K)
    D,E,var=chart.lean(chart.expression(data))
    ways=paths(D,var)
    assert ways
    order=ways[0][1]
    audit=check(D,E,order)
    assert not audit['bad']
    print(name,len(t),len(E),order,audit,flush=True)
    v=run(D,E,order,show=show)
    for j,x in primary['b'].items():
        diff=s.expand(s.sympify(v.get(j,'0'))-s.sympify(x))
        assert not diff,(name,j,diff)
    return dict(key=primary['key'],count=len(t),audit=audit,order=order,b=v)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--names',nargs='+',default=['82_23_6','91_12_0'])
    ap.add_argument('--verbose',action='store_true')
    args=ap.parse_args()
    dst=results/'v20rfbeam_star.json'
    d=(json.loads(dst.read_text(encoding='utf8'))if dst.exists()else
       dict(method='Independent N=1 Star and Gaussian transfer, exact, K normalization.',rows={}))
    for name in args.names:
        d['rows'][name]=verify(name,args.verbose)
        dst.write_text(json.dumps(d,indent=1,default=str)+'\n',encoding='utf8')
        print('passed',name,flush=True)

