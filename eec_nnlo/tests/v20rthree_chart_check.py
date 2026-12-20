"""Check every old letter and the independent positive-Jacobian substitution."""
from math import prod
import v20rthree_chart as C
from v20rthree_adj import adjacent_paths,planned
from v20rthree_zero import R,Q,E,save,orbits


def chart_check(key,branch,index):
    group=orbits()[key]
    e=tuple(t for t in group["members"][key][0]if t!=3)
    obj=planned(e,branch)
    knots=tuple(branch.get("knots",()))
    ids=(obj.F if knots else obj.C)["keys"]
    if branch.get("shifted"):
        ids=tuple(ids)+(0,)
    mode=C.joint_mode(key,branch)
    D,J,M=C.chart(obj,knots,True,mode)
    for shift in (0,3):
        point=[Q(i+2+shift,2*i+5)for i in range(12)]
        x,y=point[:2]
        target=list(point)
        target[0]=1/x
        target[1]=y/x
        jac=x**(-3)
        r={2:target[0],3:target[1],4:Q(1)}
        total=sum(r.values())
        if mode!="plain":
            i,j=[ids.index(m)+2 for m in (23,0)]
            a,b=point[i],point[j]
            if mode=="sum":
                target[i]=a/(1+b)
                target[j]=a*b/(1+b)
                jac*=a/(1+b)**2
            else:
                target[j]=a*b
                jac*=a
        for i,m in enumerate(ids,2):
            if m>=28:
                continue
            weight=sum(v for h,v in r.items()if m&(1<<h))if m else Q(1)
            target[i]*=total/weight
            jac*=total/weight
        if branch.get("shifted"):
            H=1+sum(point[2+i]for i,m in enumerate(ids)if m>=28)
            target[2+ids.index(0)]*=H
            jac*=H
        values=[E.pp(k)(*point) for k in E.Set(D).keys]
        def monom(v):
            a,h=v
            return a*prod(y**m for y,m in zip(values,h,strict=True))
        assert monom(J)==jac
        for k,m in zip(E.Set(obj.D).keys,M,strict=True):
            assert E.pp(k)(*target)==monom(m)
    return dict(key=key,branch=index,mode=mode,old_letters=len(M),new_letters=len(D),points=2)


def run():
    records=[]
    for key in (11,55,58,105,106,131,155,159):
        branches=adjacent_paths(key) if key in (55,131) else orbits()[key]["paths"]
        for j,b in enumerate(branches):
            records.append(chart_check(key,b,j))
    from v20rthree_shared import plans
    records.append(chart_check(159,plans()[159],"shifted"))
    moments=[C.compare(11,0),C.compare(58,0)]
    save(R.results/"v20rthree_chart_check.json",dict(factors=records,periods=moments))
    print("all chart letters match",len(records),flush=True)


if __name__=="__main__":
    run()
