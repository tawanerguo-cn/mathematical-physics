"""Test N=2 insertions against the expanded physical-distance table."""
from v20rfour import shifts,newton_data,rvalues
from v20rfsquare_fast import QReduce,seeds,results,transports
from flint import fmpq as Q
import json
import sympy as s

def run():
    f=json.loads((results/'v20rfsquare_fast_N2.json').read_text(encoding='utf8'))
    assert f['complete']
    lookup={(tuple(x['I']),tuple(x['J']),x['c']):x for x in f['groups']}
    R=QReduce(6);E=transports()
    out=[]
    for j,I,J,T in seeds(2):
        if j!=3:continue
        if len(I)==3 and not J:continue
        if len(I)==4:T=[row for row in T if row[0]==0]
        W=newton_data(T)
        K=J*3
        A=dict(shifts(2,2,J))[K]
        for c,w in sorted(W.items()):
            U=list(rvalues({c:A*w}))
            h=lookup[I,K,c]
            P=R.integrate(I,K,U)
            v=E[I[0]](P)
            assert all(s.expand(r-s.sympify(q))==0 for r,q in zip(v,h['b']))
            row=dict(I=I,J=K,c=c,expanded=len(U),exact=True)
            out.append(row)
            print(row,flush=True)
    assert len(out)==8
    (results/'v20rfsquare_N2_check.json').write_text(json.dumps(dict(
        checks=out,total_expanded=sum(r['expanded']for r in out)),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

