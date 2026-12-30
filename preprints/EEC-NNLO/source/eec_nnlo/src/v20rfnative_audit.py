"""Enumerate candidate zero-b-slope faces for the entire native series."""
from collections import Counter
import json
from v20rayaudit import audit
from v20connection import initial
from v20rfour import base_rows,results

def run():
    table=Counter()
    for j,I,J,P in base_rows():
        if I!=(7,13):continue
        assert set(J)<={7,13}
        for c,k,x,d,v,q in P:
            a,l,e,m,z=d
            assert m>=0 and min(l,e,z)>=-1 and (l,z)!=(-1,-1)
            if z<0:assert x[2]-a-e+1>=0
            table[tuple(i for i,g in enumerate(d)if g<0)]+=1
    out=[]
    for edges,n in sorted(table.items()):
        D=initial((7,13,15),edges,(7,13))
        order=[1,2,3,4,5]+[i+7 for i in edges]
        V=audit(D,{(0,)*len(D):1},order,False)
        flat=[r for r,z,m in V if not z]
        d=len(edges)+2
        expected={(0,0,0)+(-1,)*d}
        expected.update((0,0,0)+tuple(int(i==j)for j in range(d))for i in range(d))
        if 4 in edges:expected.add((0,1,0,-1,0)+(-1,)*len(edges))
        assert set(map(tuple,flat))==expected,(edges,flat)
        assert all(edges[:i]+edges[i+1:]in table for i in range(len(edges)))
        print(edges,n,len(V),flat,flush=True)
        out.append(dict(edges=edges,count=n,axes=order,rays=len(V),flat=flat))
    (results/'v20rfnative_fan.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
