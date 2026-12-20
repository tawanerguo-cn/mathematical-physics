"""Exact rational event and polynomial symmetry tests for cdrg5."""
from cdrg5_eval import *
import abel5
def abelian_J1():
    tab=[zero() for _ in range(5)]
    @lru_cache(None)
    def ip(a,b):
        return sum(c*p for c,p in zip(abel5.dots(a,b),C.gens()) if c)
    rows,kernels=abel5.load()
    for i,j,sign,mult,name,v in rows:
        for n,t,c in kernels[name]:
            a=sign*mult*c*prod(ip(v[k],v[h]) for k,h in t)
            tab[n]+=a
    return [r/(4*192) for r in tab]
def invariants():
    A=load1()
    for g in A['ghost'][0]:assert not g
    for h,ref in zip(A['raw'][0],abelian_J1()):assert h/NORM==ref
    for s in [(1,0,2,3,4),(0,1,3,2,4),(0,1,2,4,3)]:
        y=[C.gens()[pairs.index(tuple(sorted((s[i],s[j]))))] for i,j in pairs]
        for tag in ('raw','ghost'):
            for row in A[tag]:
                for h in row:assert h.compose(*y)==h,(s,tag)
    print('S2 x S3 symmetry, FFF agreement, ghost FFF zero for every D power',flush=True)
def rational():
    case=json.loads((BASE/'pure5_rational.json').read_text())
    p=np.array(case['integers'],int);den=int(case['denominator'])
    x=[F(int(v),den**2) for v in sij(p)]
    t=time.time()
    r,g=exact(x)
    values=[str(a+b) for a,b in zip(r,g)]
    print('raw+ghost',values,'time',time.time()-t,flush=True)
    assert values==case['exact']
    record=dict(input='pure5_rational.json',raw=list(map(str,r)),ghost=list(map(str,g)),total=values,finite_J1={})
    for D in [F(4),F(7,2)]:
        J1=poly(D)
        record['finite_J1'][str(D)]=[str(f(*x)) for f in J1]
    (BASE/'cdrg5_exact.json').write_text(json.dumps(record,indent=2)+'\n')
if __name__=='__main__':invariants();rational()
