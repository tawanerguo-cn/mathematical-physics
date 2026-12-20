"""Dual subspace reduction before the last two rapidity axes."""
from v20rfseven_guard import install
if __name__=='__main__':install(855)
from v20backrrone_half import *
from v20backgap12_compress import dual,cancel
from v20jetr import pp
import v20backrrone_stage as stage

def push(D,T,order,N,verbose=False,keep=2):
    Z=mzv(N);C=Z.base
    V={c:vectors(k,N) for c,k in T.items()}
    for i,j in enumerate(order[:-keep]):
        L=Stage(D,order[i:])
        idx=Set(D).lookup.get(L.x0)
        omit=idx is None or all(k[idx]>=0 for rows in V.values()for k in rows)
        D,C=L.advance(C,Z,omit)
        X={c:cancel(forward(x,L),tuple(sorted(D)))for c,x in V.items()if x}
        if any(X.values()):D,C,V=dual(D,C,X,True,False)
        else:V={}
    print('final axes',[(str(pp(k)),bool(m))for k,m in D.items()],flush=True)
    return D,C,V

def exam(k,name,plan,order,trial=True):
    for n,fs,rows in inputs(k):
        if n==name:break
    else:return
    print(k,name,len(rows),flush=True)
    h,f,A,g=shape(fs,rows)
    M=tangent(plan)
    def go(h,A,ids):return changed(h,A,ids,M,order)
    if trial:
        ids=tuple(j for j in (2,4,5,6)if any(w[j]for c,u,v,w in A))
        D,T,seq,tilt=go(h,A,ids)
        E,C,V=push(D,T,seq,5,True)
        print('span',C.nrows(),sum(map(len,V.values())),flush=True)
        return
    ans=stage.stage_eval(h,f,A,g,True,chart=go,backend=Half(),pusher=push)
    print('done',k,name,[v['-4']for v in ans.values()],flush=True)
    path=results/f'v20backrrone_d4_{k}_{name}.json'
    path.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    k=int(sys.argv[1]);name=sys.argv[2]
    p=(0,1,2,0)
    order=(2,3,0,1)
    exam(k,name,(p,(0,1,2)),order,'--solve'not in sys.argv)
