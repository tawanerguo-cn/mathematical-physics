from v15gauss import *
from collections import defaultdict
c=defaultdict(list)
def B(a,b,j):
    return S.rf(a,j)/S.rf(a+b,j)
for (i,j,m,o,p,r,w),v in terms():
    c[r,w].append(v*B(h-2,h,i)*B(2*h-4,h-2,j)*B(2,2*h-1,m)*B(2,3*h-3,o)*B(2,2*h,p))
def simplify(ls):
    from math import prod
    rows=[S.fraction(S.cancel(x)) for x in ls]
    P=1
    for d in set(d for a,d in rows):P=S.lcm(P,d)
    return S.factor(sum(a*S.div(P,d,h)[0] for a,d in rows)/P)
out={}
for (i,j),L in c.items():
    v=simplify(L)
    print(i,j,len(L),v,flush=True)
    if v:out[str(i)+','+str(j)]=str(v)
(root/'results/v15gauss_coeff.json').write_text(json.dumps(out,indent=1)+'\n')
