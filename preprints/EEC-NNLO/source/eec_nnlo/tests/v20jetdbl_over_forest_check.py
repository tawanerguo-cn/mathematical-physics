"""Alternative angular checks for all three forest pieces of the Euler identity."""
from v20jetdbl_over_euler import *
from v20jthirteen import BothFractions,integral,audit0
from v20jetline import run_case
class Wick(BothFractions):
    _angular=Geometry._angular
def check():
    ctx.cap=16
    G,V=partition(keys[0],4)
    refs=json.loads((results/'v20cycleeuler_114_4.json').read_text(encoding='utf8'))['rows']
    target=results/'v20jetdbl_over_audit114trees.json'
    out={}
    for k,L in reversed(list(V.items())):
        if not k[2]:continue
        print('start',k,len(L),flush=True)
        if k[1]==(0,4):
            method='Schwinger'
            path=(7,11,4,1,0,2)
            cases(44)[k]=L
            T=normalise(run_case(*k,path,mzv(8),8,col=44),6)
        else:
            method='Wick'
            path=(4,11,3,10,0,1)
            R=Wick(*k)
            D,E=R.lean(R.expression(4,L))
            print(len(E),audit0(D,E,path),flush=True)
            T=integral(D,{4:E},path,True,True)[4]
        ans={str(i):str(v)for i,v in T.items()if v}
        diff=delta(ans,refs[str(k)]['b'])
        out[str(k)]=dict(method=method,order=path,b=ans,difference=diff)
        print('difference',k,diff,flush=True)
        target.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()

