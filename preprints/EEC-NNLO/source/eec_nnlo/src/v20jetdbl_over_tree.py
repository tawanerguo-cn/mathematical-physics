"""One/zero massive triple plus W. The D02 pole can have order three."""
from v20jetdbl_over import read,results
from v20treecalc import evaltree,ctx,sectors
from v20star import Star
from v20fraction import FractionChart
from v20rayform import mul
import json,time
class Higher:
    def _bare(self,X,D,d):
        if D[0]>=-2:return super()._bare(X,D,d)
        assert D[0]==-3
        T=super()._bare(X,(-2,)+D[1:],d)
        c,h=self.K.product([(self.z[2],1),(self.L[2],1),(self.w[2],-1)])
        return mul(T,(c/2,h))
class A(Higher,Star):pass
class F(Higher,FractionChart):pass
def cases():
    return {k:v for k,v in read().items()if 15 in k[0] and len(k[0])<3}
def method(k):
    return F if len(k[1])>1 and 4 in k[1]else A
def probe():
    ctx.cap=14
    for i,(k,V)in enumerate(cases().items()):
        for kind in ([A,F]if 4 in k[1]else[A]):
            for j in ((0,)if kind==F else sectors(k[1])):
                R=kind(*k,j)
                H,T=R.lean(R.expression(4,V))
                op=R.paths(H)
                print(i,k,kind.__name__,j,len(T),len(op),op[:1],flush=True)
def run(which=None,show=False):
    out=results/'v20jetdbl_over_tree.json'
    Y=json.loads(out.read_text(encoding='utf8'))if out.exists()else {}
    st=time.monotonic()
    for i,(k,V)in enumerate(cases().items()):
        if (which is not None and i not in which)or str(i) in Y:continue
        print(i,k,'start',round(time.monotonic()-st,2),flush=True)
        try:v=evaltree(k,4,show=show,data=V,kind=method(k))
        except (NotImplementedError,AssertionError) as e:
            print('failed',i,type(e).__name__,e,flush=True)
            if show:raise
            continue
        print(i,'done',round(time.monotonic()-st,2),flush=True)
        Y[str(i)]=v
        out.write_text(json.dumps(Y,indent=1)+'\n',encoding='utf8')
    return Y
if __name__=='__main__':
    import sys
    if 'probe'in sys.argv:probe()
    else:run(set(map(int,sys.argv[1:]))or None)

