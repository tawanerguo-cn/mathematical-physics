"""Construct and replay the finite path cover of single-triple RR graphs."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rfglobal_paths import *
def relevant():
    T=load()['physical'];Q=defaultdict(set)
    for M,p,J,c in T:
        I=tuple(sorted(set(M)-{15}))
        if len(I)>1 or 15 not in M:continue
        for a in range(len(p)+1):
            for s in combinations(p,a):
                if s not in ((0,3,4),(1,2,4),(0,1,2,3)):
                    if len(J)>1:
                        assert len(J)==2 and J[0]&J[1]==J[0] and (J[1]-J[0]).bit_count()==1
                        Q[I,s].update((a,)for a in J)
                    else:Q[I,s].add(tuple(J))
    for p in [(0,1),(0,2),(0,4),(1,2),(2,4)]:
        for a in range(len(p)+1):
            for s in combinations(p,a):
                for I in [(),(7,),(13,)]:
                    Q[I,s].update(((7,),(13,)))
    for p in [(0,4),(3,4)]:
        for a in range(len(p)+1):
            for s in combinations(p,a):
                for J in [(5,),(6,)]:Q[(13,),s].add(J)
    return [(I,s,J)for (I,s),W in sorted(Q.items())for J in sorted(W)
        if not any(set(J)<set(K)for K in W)]
def solve():
    T=relevant()
    print(len(T),flush=True)
    R=Counter()
    for i,k in enumerate(T):
        q=plan(k)
        if q:
            L={t for v in q['layers']for w in v['letters']for t in w}
            R[q['kind']]+=1
            if L-{'-1','1'}:print(i,k,q['chart'],q['path'],sorted(L),flush=True)
        else:
            print(i,k,'FAIL',flush=True)
            R['fail']+=1
    print(R,flush=True)
if __name__=='__main__':solve()
