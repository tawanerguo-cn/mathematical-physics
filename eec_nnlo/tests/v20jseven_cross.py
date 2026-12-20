"""Re-evaluate selected 7/15 groups in independent coordinates."""
from v20jseven import domain,stored,ctx,results,rank
from v20jseven_pack import validate,LABELS
from v20jseven_run import Solver
import json,sys,time
import sympy as sy

# The half-line recursion is shared. The Gaussian source representations,
# energy charts and endpoint regulators differ between the two calculations.
JOBS=[
    (((7,15),(),()),0,'raw'),
    (((7,15),(2,),()),1,'raw'),
    (((7,15),(3,),()),2,'geometry'),
    (((7,15),(4,),()),0,'star'),
    (((7,15),(4,),()),0,'beta'),
    (((7,15),(4,),(3,)),0,'squeeze'),
    (((7,15),(4,),(7,)),2,'star'),
    (((7,15),(2,4),()),0,'fraction_3'),
    (((7,15),(2,4),()),0,'isolated'),
    (((7,15),(0,1),(13,)),0,'star_0'),
]
def isolated(solver,k,c):
    """Select every raw term which reaches the zero-slope face, and put
    these terms in a chart where u=infinity is the only problematic axis."""
    from v20jseven_path import geometry,paths,check
    from v20jseven import cases,result
    affected=[];safe=[];ids=[]
    for i,t in enumerate(cases(c)[k]):
        D,E,var=geometry(k,c,[t],'fraction')
        order=paths(D,var)[0][1]
        if check(D,E,order)['bad']:
            affected.append(t);ids.append(i)
        else:safe.append(t)
    assert ids==[3,16,20,36]
    a=solver.one(k,c,safe,'fraction')
    b=solver.one(k,c,affected,'squeeze')
    assert not a['audit']['bad'] and b['u_face']['zero']
    assert b['audit']['bad']==[([-int(i==4)for i in b['order']],0,0)]
    total={int(j):sy.sympify(a['b'].get(j,'0'))+sy.sympify(b['b'].get(j,'0'))for j in a['b'].keys()|b['b'].keys()}
    return result(dict(count=len(cases(c)[k]),order=[a['order'],b['order']],
                       audit=[a['audit'],b['audit']],u_face={**b['u_face'],'source_indices':ids,'squeezed_b':b['b']}),total)

def run():
    ctx.cap=max(ctx.cap,14)
    D,U=validate();solver=Solver(use_left=True)
    path=results/'v20jseven_cross.json'
    saved=json.loads(path.read_text(encoding='utf8'))if path.exists()else []
    for k,c,other in JOBS:
        if (k,c)not in U:continue
        v=U[k,c]
        if v['method']==other:continue
        ID=str((k,c,other))
        if any(y['id']==ID and y['exact']==v['b']for y in saved):continue
        t=time.monotonic()
        kind,_,index=other.partition('_')
        if kind=='isolated':w=isolated(solver,k,c)
        else:w=solver.one(k,c,D[k][c],kind,'--verbose'in sys.argv,int(index or '0'))
        if int(index or '0')>0:
            assert w['order']!=tuple(v['order'])
            assert w['u_face']['last']!=v['u_face']['last']
        assert v['count']==w['count']
        for j in set(v['b'])|set(w['b']):
            a=sy.sympify(v['b'].get(j,'0'));b=sy.sympify(w['b'].get(j,'0'))
            assert not sy.expand(a-b),(k,c,j,a-b)
        saved.append(dict(id=ID,method=v['method'],second=other,original_order=v.get('order'),
           other_order=w['order'],count=w['count'],exact=v['b'],zero_differences=list(range(-5,2)),
           other_audit=w['audit'],other_face=w.get('u_face')))
        print(ID,v['method'],round(time.monotonic()-t,3),flush=True)
        path.write_text(json.dumps(saved,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
