"""Compare proposed physical scaling regions directly with the primitive Schwinger fans."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import sys,json
from collections import Counter,defaultdict
from itertools import permutations
from v20input import results
from v20backfan_faces import data
from v20backfan_four import power

def identified(cut,e):
    j=len(set(e))
    if cut=='UV':
        q={3:0,5:0,9:-1,6:0,10:1,12:-1,7:0,11:-1,13:-1,14:-1}
        for x in (0,1):
            for a in (0,1):
                p=(x,1-x,2+a,3-a)
                def shift(m):return sum(1<<p[i]for i in range(4)if m>>i&1)
                A=set(map(shift,e))
                if not {7,10}<=A:continue
                v=[0,1-2*x]
                yield tuple([v[k^a]for k in (0,1)]+[-1-q[shift(m)]for m in sorted(set(e))]),(x,a)
    elif cut=='RR':
        for perm in permutations((2,3,4)):
            p=(0,1,*perm)
            def shift(m):return sum(1<<p[i]for i in range(5)if m>>i&1)
            A=set(map(shift,e))
            if not {21,26}<=A:continue
            yield tuple([int(i!=2)for i in perm]+[-power[shift(m)]for m in sorted(set(e))]),perm

def check(cut):
    hist=Counter();bad=defaultdict(list);good=defaultdict(list)
    for i,(e,M,V,w,s,a) in enumerate(data(cut)):
        ids=dict(identified(cut,e))
        pos={tuple(v):j for j,v in enumerate(V) if w[j]>0 and s[j]==4*w[j] and a[j]<=0}
        for k,j in pos.items():
            hist['matched' if k in ids else 'extra',w[j],a[j]]+=1
            if k not in ids:bad[i].append([j,list(k),w[j],a[j],e])
            else:good[i].append([j,ids[k],w[j],a[j]])
        for k,P in ids.items():
            if k not in pos:
                if list(k) in V:
                    z=V.index(list(k))
                    hist['inactive',w[z],a[z]]+=1
                else:
                    hist['missing',0,0]+=1
                    bad[i].append([None,list(k),0,0,e])
    print(cut,hist,'samples',list(bad.items())[:4],flush=True)
    obj=dict(cut=cut,counts=[[*row,v]for row,v in sorted(hist.items())],good=good,bad=bad)
    (results/f'v20backfan_match_{cut}.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':
    for cut in sys.argv[1:]or ['UV','RR']:check(cut)
