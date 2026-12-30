"""Undo the two artificial J denominators in a test containing each
of the two independent two-body angular poles. All Laurent coefficients
must match across the 105,106,107 algorithms.
"""
import v20jettwin_checks as check
from v20jettwin_checks import periods,results,perf_counter,s,json
from v20jettwin_ang import group,geo
from itertools import product

def joint(i):
    J,T=group(i)
    out=[]
    for D,weight in [([0,-1,0,-1,1],1),([0,-1,-1,0,1],2)]:
        u,v,a,d,k=D
        m=(1-u-v,1-a-d,-u-a-k,-v-d-k)
        for a in product(*[tuple(j for j in range(4)if (mask>>j)&1)for mask in J]):
            X=[v-z+a.count(k)for k,(v,z)in enumerate(zip((1,1,1,0),m))]
            out.append([99,0,X,D,weight,1])
    return J,out
def run():
    tic=perf_counter();G=periods(6)
    doc={}
    for i in (105,106,107):
        J,rows=joint(i)
        check.one=lambda n:(J,rows)
        row=check.solve(i,G)
        if i==105:row=[s.S.Zero]+row
        print('computed',i,row,round(perf_counter()-tic,2),flush=True)
        if i==105:ref=row
        else:
            d=[s.expand(a-b)for a,b in zip(row,ref)]
            print('difference',d,flush=True)
            assert not any(d),d
        doc[i]=dict(test_rows=rows,b=list(map(str,row)))
    (results/'v20jettwin_identity.json').write_text(json.dumps(doc,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
