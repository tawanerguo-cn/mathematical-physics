"""RR all-angle series, four-particle branch with a cycle.
The code uses the same transverse variables and signs as v20cycle.
"""
from v20rfour import *
allowed=((0,3,4),(1,2,4),(0,1,2,3))
def chosen():
    for i,(I,J,P)in enumerate(group_rows(1)):
        if I not in ((13,15),(13,15,15),(15,),(15,15)):continue
        D=defaultdict(list)
        for t in P:
            p=tuple(j for j,a in enumerate(t[3]) if a<0)
            if p in allowed[:2]or I[0]==15 and p==allowed[2]:D[p].append(t)
        for p,r in D.items():yield i,I,p,J,r
def write_selected():
    tab=list(chosen())
    assert sum(len(t[-1])for t in tab)==18678
    save_lines(results/'v20rfcycles_rows.jsonl.gz',tab)
    print('groups',len(tab))
@lru_cache(None)
def data():
    out=defaultdict(list)
    with gzip.open(results/'v20rfcycles_rows.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            i,I,p,J,R=json.loads(line)
            for c,b,x,D,n,d in R:
                out[tuple(I),tuple(p),tuple(J),c].append((b,tuple(x),tuple(D),Q(n,d),i))
    return dict(out)
if __name__=='__main__':write_selected()
