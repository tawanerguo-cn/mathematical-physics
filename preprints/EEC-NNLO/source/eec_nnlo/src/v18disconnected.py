"""Unit-argument angular kernel checks on every disconnected RR family."""
from v17global import *
from v16all import group
from v16atlas import gather
def disconnected(e):
    A=1
    for _ in range(5):
        for v in e:
            if v&A:A|=v
    return not A&2
def analyze(e,L):
    f=factors(e)[3];n=len(set(e))+3
    S=defaultdict(int)
    for m,c in f.terms():
        m=tuple(map(int,m))
        if m[2]==1:S[m[:n]+m[n:-1]]+=c
    B=set(m[n:]for m,c in S.items()if c)
    assert (0,)*10 not in B
    @lru_cache(None)
    def hits(m):
        return max([0]+[1+hits(tuple(i-j for i,j in zip(m,p)))for p in B if all(i>=j for i,j in zip(m,p))])
    return Counter(hits(m)for m in L)
def run():
    out=[]
    for T in (group(),gather()):
        data=[[e,analyze(e,L)]for e,L in sorted(T.items())if disconnected(e)]
        C=sum((v for e,v in data),Counter());print(len(data),C,flush=True)
        out.append(data)
    (root/'results/v18disconnected.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':run()
