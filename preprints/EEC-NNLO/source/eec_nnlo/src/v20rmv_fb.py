"""Commuting-order (Fubini) intersections for the residual 24 pentagons."""
from v20rmv_merge import *
def check(F,cap=56):
    D={0:F}
    for level in range(1,10):
        pending={}
        for r,W in D.items():
            if r.bit_count()!=level-1:continue
            if not W:return D,r
            for j in range(len(names)):
                if r>>j&1 or not any(cache[s].degrees()[j] for s in W):continue
                H=step(W,j,cap)
                if H is None:continue
                u=r|(1<<j)
                if u not in pending:pending[u]=set(H)
                else:pending[u].intersection_update(H)
        D.update({u:tuple(sorted(W))for u,W in pending.items()})
        if not pending:break
    return D,None
def run():
    from v20rmv_cgraph import graphsolve,complete,project
    obj=[]
    for r in residual():
        E,N=tuple(r['E']),tuple(r['N']);ok=False
        for style in range(2):
            for fix in (2,1,0):
                F=chart(E,N,fix,style);d,o=check(F)
                if o:ok=True;break
            if ok:break
        assert ok
        cg=graphsolve(F,complete(F));assert cg
        g=complete(F);W=F;path=[]
        for axis in cg:
            W,g=project(W,g,names.index(axis))
            path.append(dict(axis=axis,letters=len(W),edges=len(g)))
        assert not W
        s=o;fb=[]
        while s:
            for j,x in enumerate(names):
                q=s^(1<<j)
                if q in d and q<s and step(d[q],j,56)is not None:
                    assert set(d[s])<=set(step(d[q],j,56))
                    fb.append(dict(axis=x,letters=len(d[s])))
                    s=q
                    break
            else:raise AssertionError
        obj.append(dict(E=E,N=N,ids=r['ids'],fix=fix,style=style,polys=F,graph=cg,graph_steps=path,
                        fubini=''.join(q['axis']for q in fb[::-1]),states=len(d),fubini_steps=fb[::-1]))
        print(E,N,style,fix,cg,obj[-1]['fubini'],len(d),len(cache),flush=True)
    return obj
if __name__=='__main__':
    obj=run()
    (results/'v20rmv_pent.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
