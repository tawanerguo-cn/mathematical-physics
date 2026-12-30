"""Apparent-pole test in the angular case with t+u-2tu."""
from v20jpent_rw import *
from v20jric_exact import alternating6
from v20rvjet_afinal import split,assemble
import json
def checkhalf(F,Y):
    T0,T1,T2=map(mat,F)
    dim=T0.nrows()
    M=(T0,T2,-(T0+T1+T2))
    data=[]
    # t=s/(1+s) maps t=1/2 to s=1.
    G=alternating6()
    for n in range(7):
        Q0=defaultdict(lambda:Mat(dim,1))
        for k in range(n+1):
            for c,x0 in split(Y[n-k]).items():
                for w in product(range(3),repeat=k):
                    x=x0
                    for m in reversed(w):
                        x=M[m]*x
                        if not x:break
                    if not x:continue
                    x=T2*x
                    if not x:continue
                    v=G(tuple([0,1,-1][j]for j in w))
                    for y in s.Add.make_args(s.expand(c*v)):
                        z,p=y.as_coeff_Mul()
                        if z:Q0[p]+=Q(str(z))*x
        failed=[i for i,h in enumerate(assemble(Q0,dim))if h]
        data.append(failed)
        print('t=1/2',n,len(failed),failed[:12],flush=True)
        if failed:print([v for v in assemble(Q0,dim)if v][:5],flush=True)
    return data
if __name__=='__main__':
    F,Y=edge()
    a=checkhalf(F,Y)
    (results/'v20jpent_checkhalf.json').write_text(json.dumps(a)+'\n',encoding='utf8')

