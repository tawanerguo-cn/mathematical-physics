from flint import ctx
"""Newton fan checks for all 16 forest remainders, and one dependent three-edge angular basis."""
import json
import numpy as np
from v20rayaudit import audit
from v20jetdbl_over_tree import cases as treecases,method
from v20jetdbl_stage import *
from v20jetdbl_run import initial_table
from v20rayform import Set
from v20fan import dd
from v20jetdbl_over import results
from types import SimpleNamespace
def audit_tree():
    ctx.cap=16
    rows=[]
    for i,(k,V)in enumerate(treecases().items()):
        S=method(k)(*k,0)
        D,T=S.lean(S.expression(4,V))
        path=S.paths(D)[0][1]
        rays=audit(D,T,path,False)
        bad=[z for z in rays if not z[1]and z[2]<=0]
        assert not bad,(i,bad)
        rows.append(dict(id=i,key=k,order=path,rays=len(rays),unshifted=bad))
    return rows
def audit_angle():
    D,C=start(MZV(5))
    T,count=projected(read())
    K=Set(D)
    sup=[np.array([[h[i]for i in range(4)]for h,v in f],dtype=np.int64)for f in K.keys]
    parts=[u for u in sup if len(u)>1]
    I=np.eye(len(parts),dtype=np.int64)
    U=np.vstack([np.c_[p,np.tile(I[i],(len(p),1))]for i,p in enumerate(parts)])
    V=dd(U)[:,:4]
    V=V[V.any(axis=1)]
    B=np.array([np.min(V@q.T,axis=1) for q in sup]).T
    found=[]
    for key in sorted(set(k for k,e,i in T)):
        A=initial_table(T,key,SimpleNamespace(D=D))
        M=np.array(list(A))
        W=V.sum(1)[:,None]+B@M.T
        m=W.min(axis=1)
        for v,w,b0 in zip(V,m,B):
            if w>0:continue
            mat=sum((D[f]*int(j)for j,f in zip(b0,K.keys)),zero(3))
            if mat.det()==0:
                assert list(v)==[0,-1,0,1]and not w
                assert mat==Mat([[1,0,0],[0,5,0],[1,3,0]])
                # The large-Q branches have powers 0 and -4b only; no +b in C_2.
                assert mat*Mat([[1],[0],[1]])==Mat([[1],[0],[1]])
                assert mat*Mat([[0],[5],[3]])==Mat([[0],[25],[15]])
                found.append(dict(key=key,ray=v.tolist(),physical_slopes=[1,5]))
    return dict(rays=len(V),formal_zero_eigenvalues=found)
if __name__=='__main__':
    out=dict(forest=audit_tree(),three_edge=audit_angle())
    print('checked',len(out['forest']),out['three_edge'])
    (results/'v20jetdbl_over_fan.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

