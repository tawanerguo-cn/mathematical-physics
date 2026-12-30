from v16group import *
def components(e):
    roots=[]
    for i in range(5):
        if any(i in p for p in roots):continue
        a=1<<i
        for _ in range(5):
            for v in e:
                if a&v:a|=v
        roots.append(tuple(j for j in range(5)if a>>j&1))
    return sorted(roots,key=len)
def raw():
    D=defaultdict(zero)
    for src in ('RRg','RRi','RRq','RRs'):
        for c,w,e,N in rrblocks(src):
            if len(components(e))<2:continue
            e,j=canonical(tuple(sorted(e)))
            P=N.compose(*maps5[j][1])
            for k,v in enumerate(w.coeffs()):
                if v:D[c,k,e]+=v*P
    return {key:v for key,v in D.items()if v}
