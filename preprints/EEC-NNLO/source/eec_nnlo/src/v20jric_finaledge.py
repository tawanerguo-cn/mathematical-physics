"""Check all zero-exponent Taylor terms of da/a after the four inner pushes."""
from v20jric_push import initialX,readstage,shape,results,P,Mat,Q
from v20jpent_finala import partial,Integrals
from collections import defaultdict
import sympy as s
import json
def edge_check(I,T):
    table=defaultdict(lambda:Mat(8,I.n))
    for (p,l),z in T.items():
        m=[0]*4
        for k,v in p:
            m[I.names[str(P[k])]]+=v
        fac=Q(2)**m[3]
        for ij,t in partial(tuple(m)).items():
            for u,q in enumerate(z.coeffs()):
                if q and u<8:table[ij][u,l]+=q*t*fac
    out={}
    for far in (False,True):
        vals=[[]for u in range(8)]
        for (i,n),M in table.items():
            if far and n< -1:continue
            if not far and (i or n>=0):continue
            # At infinity the 1/a term is the same for every simple pole.
            if n>=0:assert not i
            for k,v in enumerate(I.edge(far,abs(n+1))):
                for c,x in v.items():
                    row=M*x
                    for u in range(8-k):
                        if row[u,0]:vals[k+u].append(c*s.Rational(str(row[u,0])))
        line=[s.expand(s.Add(*v))for v in vals]
        out['infty' if far else 'zero']=list(map(str,line))
        print(far,line,flush=True)
    return out
def main():
    G,Y=initialX(False)
    T=readstage(G[-1]);assert shape(T)[1]==1
    I=Integrals(G,Y)
    out=edge_check(I,T)
    (results/'v20jric_finaledge.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    assert all(not any(map(s.sympify,row))for row in out.values())
if __name__=='__main__':main()
