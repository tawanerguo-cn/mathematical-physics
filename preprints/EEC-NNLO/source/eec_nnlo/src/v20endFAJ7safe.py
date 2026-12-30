"""Remove an apparent logarithmic ray by subtracting the scaleless W-cancelled term."""
from v20endFAJ7red import read,results,Q,defaultdict
from v20endFAJ7audit import audit0
from v20endFAJ7tree import changed,solve,Star,FractionChart,ctx
import json
from time import perf_counter

def subtract(V):
    out=defaultdict(lambda:defaultdict(Q))
    for (I,p,J),data in V.items():
        if I!=(7,15)or 4 not in p:continue
        for j,X,d,v,_ in data:
            if X[2]-sum(d)>-1:
                out[I,p,J][j,X,d]+=v
                continue
            assert X[2]-sum(d)==-1 and d[1]==1 and d[3]==0 and d[4]==-1
            # (x+y+r)s U=W-A-ys(F-U)-rs(Z-U). The W-cancelled Z^-1
            # carries the analytic-regulator contact in v20endFAJ7contact.
            for k,l,g,h in [(0,1,-1,-1),(0,2,0,-1),(1,2,2,-1),
                            (1,3,3,-1),(1,3,1,1),(2,3,4,-1),(2,3,1,1)]:
                Y=list(X)
                Y[k]+=1
                Y[l]+=1
                Y[3]-=1
                D=list(d)
                D[1]-=1
                if g>=0:D[g]+=1
                P=tuple(t for t,z in enumerate(D)if z<0)
                out[I,P,(7,7)][j,tuple(Y),tuple(D)]+=h*v
    return {k:[(j,X,d,v,61)for (j,X,d),v in sorted(Y.items())if v]for k,Y in sorted(out.items())if any(Y.values())}
def run(probe=False):
    t=perf_counter()
    ctx.cap=max(ctx.cap,14)
    V=[subtract(read(c))for c in range(3)]
    keys=sorted(set().union(*V))
    S=changed(solve,audit0=audit0)
    out=results/'v20endFAJ7safe.json'
    tab=json.loads(out.read_text(encoding='utf8'))if out.exists()else {}
    for i,k in enumerate(keys):
        if str(i)in tab and not probe:continue
        X={j:v[k] for j,v in enumerate(V)if k in v}
        F=FractionChart if 4 in k[1] and len(k[1])>1 else Star
        print('start',i,k,F.__name__,round(perf_counter()-t,1),flush=True)
        if probe:
            for c,T in X.items():
                R=F(*k)
                D,E=R.lean(R.expression(c,T))
                p=R.paths(D)[0][1]
                try:z=audit0(D,E,p)
                except ArithmeticError as ex:z=ex
                print(c,p,z,flush=True)
            continue
        z=S(k,X,kind=F)
        print('ok',i,round(perf_counter()-t,1),flush=True)
        tab[str(i)]=z
        out.write_text(json.dumps(tab,indent=1)+'\n',encoding='utf8')
    return tab
if __name__=='__main__':
    import sys
    run('probe'in sys.argv)
