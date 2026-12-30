"""Forest and one-scale low topologies in the three-color Gram descent."""
import json,time
from collections import defaultdict
import sympy as sy
from v20endFASred import read,results
from v20jetdbl_over_tree import method,ctx,evaltree
from v20rayaudit import audit
from v20jseven_face import match
from v20jetdbl_over_sum import combine
from functools import lru_cache
@lru_cache(None)
def source(c):
    return read(c)
def forest(c):
    return {k:v for k,v in source(c).items()if 15 in k[0]and len(k[0])<3}
def inspect(k,L):
    I,p,J=k
    F=method(k)(*k)
    D,E=F.lean(F.expression(4,L))
    paths=F.paths(D)
    if not paths:return F,D,E,None,[]
    order=paths[0][1]
    rays=audit(D,E,order,False)
    bad=[z for z in rays if not z[1]and z[2]<=0]
    return F,D,E,order,bad
def probe():
    ctx.cap=16
    for c in range(3):
        for i,(k,V)in enumerate(forest(c).items()):
            F,D,E,path,bad=inspect(k,V)
            print(c,i,k,len(V),len(E),path,bad,flush=True)
def generic():
    import v20jetdbl_leaf as leaf
    def flip(X,D):
        return (X[0],X[1],X[3],X[2]),(D[1],D[0],D[3],D[2],D[4])
    out={}
    for c in range(3):
        T={};skip={}
        for (I,p,J),L in source(c).items():
            if I not in [(),(7,),(13,)]:continue
            if I==(7,):
                assert all(sum(d[k]<0 for k in (1,3,4))<=1 for j,x,d,z,h in L)
            if I==(13,)and 2 in p:
                V=[(j,*flip(x,d),z,h)for j,x,d,z,h in L]
                p2=tuple(i for i,a in enumerate(V[0][2])if a<0)
                T[I,p2,J]=V
            else:
                if I!=(7,):assert not any(min(d[2],d[3])<0 for j,x,d,z,h in L)
                skip[str((I,p,J))]=len(L)
        y=leaf.evaluate(T)
        z=leaf.evaluate(T,(1,2,0))
        assert all(not sy.expand(a-b)for a,b in zip(y,z,strict=True))
        out[c]={'naively_scaleless_before_contact':skip,'records':sum(map(len,T.values()))+sum(skip.values()),
                'b':{str(i-5):str(a)for i,a in enumerate(y)if a}}
        print(c,out[c]['b'],flush=True)
    (results/'v20jetdbl_gram_leaf.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
def run():
    path=results/'v20jetdbl_gram_tree.json'
    bank=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    st=time.monotonic();ctx.cap=16
    for c in range(3):
        for i,(k,V)in enumerate(forest(c).items()):
            tag=str((c,i))
            if tag in bank:continue
            F,D,E,order,bad=inspect(k,V)
            print(c,i,k,len(E),round(time.monotonic()-st,1),bad,flush=True)
            if not order:
                from v20cycleforest import record
                unit=record(k,c,V)
                unit['count']=unit['terms']
            else:unit=evaltree(k,c,data=V,kind=method(k))
            unit['c']=c
            if bad:
                mat,correction=match(D,E,F.vars,order,dict(bad=bad))
                assert mat['zero']
                unit['face']=mat
                unit['before']=unit['b']
                unit['b']={str(i):str(z)for i,z in combine(unit['before'],correction).items()}
            bank[tag]=unit
            path.write_text(json.dumps(bank,indent=1)+'\n',encoding='utf8')
def main():
    import sys
    if 'probe'in sys.argv:probe()
    elif 'leaf'in sys.argv:generic()
    else:run()
if __name__=='__main__':main()

