"""Aggregate finite-J=2 amplitudes in five-particle permutation orbits before integrating."""
from cdr_project5 import make,labels
from cdrq5_laplace import F,MAPS,ROOT
from collections import defaultdict
import time,resource,json
perm={}
def canonical(m):
    if m not in perm:
        v=[tuple(m[i] for i in order) for order in MAPS]
        least=min(v)
        for k in v:perm[k]=least
    return perm[m]
def coeff(P):
    d=defaultdict(F)
    q=P.to_dict()
    for e,v in q.items():
        u=canonical(tuple(map(int,e)))
        d[u]+=v
    return [[list(m),int(c.p),int(c.q)] for m,c in sorted(d.items()) if c]
def run(resume=False):
    start=time.time()
    target=ROOT/'build'
    target.mkdir(exist_ok=True)
    for family in ['q','s','i','g']:
        for D in [4,5,6,7,8,10]:
            path=target/f'cdrq5_j2_{family}_{D}.json'
            if resume and path.exists():continue
            qs=make(family,D,2)
            d={family+'_'+k:coeff(P) for k,P in zip(labels[family],qs,strict=True)}
            print(family,D,[len(x) for x in qs],[len(x) for x in d.values()],time.time()-start,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
            path.write_text(json.dumps(d,separators=(',',':'))+'\n')
            del qs,d
if __name__=="__main__":
    import sys
    run("--resume" in sys.argv)
