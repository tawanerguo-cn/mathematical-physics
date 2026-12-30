"""Reproduction of the three-edge cycles directly integrable in the basic chart."""
from v20cycleface import *
def direct(k,c,show=True):
    ctx.cap=15
    I,p,J=k
    q,T=orient(k,c)
    if not T:return
    idx=T[0][-1]
    S=Cycle(I,q);E=S.expression(T)
    order=(2,6,4,0,7,3,8)
    rays=audit(S.D,E,order,show)
    assert all(n or m>0 or r==[0,0,0,0,0,1,0] and not m for r,n,m in rays)
    V=normalise(action(S.D,vectors(E,9),order,mzv(8),9,show),7)
    H=dict(I=I,edges=p,J=J,id=idx,count=len(T),order=order,b={str(i):str(v)for i,v in V.items()if v})
    (results/f'v20cycle_{idx}_{c}.json').write_text(json.dumps(H,indent=2)+'\n',encoding='utf8')
    ordinary(k,c,show)
    gc.collect()
if __name__=='__main__':
    import sys
    todo=sys.argv[1:]or ['4']
    ks=jobs[:2]+[((13,15),(1,2,4),())]
    for c in map(int,todo):
        for k in ks:
            if k in cases(c):
                print('running',k,c,flush=True)
                direct(k,c,False)
