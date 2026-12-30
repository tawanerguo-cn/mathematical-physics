"""Insert T = Q023 in a regulated (7,15) graph with a joint r=0 face."""
import sympy as sy
from v20endFApoleang import groups,Q,canceled
from v20endFAmain import evaluate4,vertical,runh,formwords,exact
from v20endFAred import red1
from v20endFAtransport import integrate
from v20endFAres import evaluate
from v20endFAresW import integral
from v20endFAcollect import vector,sumv,powers,read,results
from v20jseven_face import match
from v20jseven_path import check
from v20treecalc import evaltree,ctx
from v20star import Star
from v20fraction import FractionChart
import json
def probe(e=0):
    idx=771
    c=6+e
    orient=3 if e==2 else 1
    X=(int(e!=0),0,-1-int(e!=0),0)
    D=(-int(e==1),1,-int(e==2),0,-1)
    key=((7,15),tuple(j for j,d in enumerate(D)if d<0),())
    V0=[(0,X,D,Q(1),0)]
    ctx.cap=max(ctx.cap,16)
    F=FractionChart if e else Star
    chart=F(*key)
    U,M=chart.lean(chart.expression(0,V0))
    path=chart.paths(U)[0][1]
    H=check(U,M,path)
    assert len(H['bad'])==1,H
    data=evaltree(key,0,data=V0,kind=F)
    assert data['forest'][0]==path
    acc,shift=match(U,M,chart.vars,path,H)
    assert acc['zero']
    ref=sumv(vector(data),shift)
    print('reference',ref,flush=True)
    rows=[]
    for i,j,m in ((0,2,0),(0,3,1),(2,3,4)):
        Y=list(X)
        Y[i]+=1;Y[j]+=1
        delta=list(D)
        delta[m]+=1
        rows.append((c,0,tuple(Y),tuple(delta),1,1))
    groups()[idx]=[7,13,15],[],rows
    plain=[z for z in rows if z[3][4]>=0]+list(canceled(idx,c))
    groups()[792]=[7,13,15],[],plain
    def cached(name,call):
        path=results/name
        if not path.exists():call()
        return vector(read(name))
    def angular():
        for op in (evaluate4,vertical,runh,formwords,exact):op(idx,orient,c)
    def regular():
        red1(792,c,False)
        integrate(792,c)
    a=cached(f'v20endFApoleexact_{idx}_{orient}_{c}.json',angular)
    v=cached(f'v20endFAcore_792_{c}.json',regular)
    if e==2:
        groups()[idx]=[7,13,15],[],[(i,j,x,(d[0]+d[2],d[1],0,d[3],d[4]),n,q)for i,j,x,d,n,q in rows]
    L=cached(f'v20endFApoleexact_781_1_{c}.json',lambda:evaluate(c,1,(idx,)))
    W=integral(c,indices=(idx,))
    delta=sumv(a,v,L,W,{j:-p for j,p in ref.items()})
    print('delta',e,delta,flush=True)
    assert not any(delta.values())
    out=dict(X=X,D=D,direct=ref,raw=sumv(a,v),log=L,W=W,delta=delta)
    (results/f'v20endFAresmatch_{e}.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    for e in map(int,sys.argv[1:]):probe(e)
