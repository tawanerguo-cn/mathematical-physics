from v18separate import *
def read():
    with gzip.open(root/'results/v18quartet.json.gz','rt')as f:
        for line in f:
            c,k,e,U=json.loads(line)
            for m,v in U:
                assert not any(int(i)for i,(a,b)in zip(m,edges)if b==4)
                yield c,k,e,list(map(int,m)),Q(v)
def conf(e,M):
    A=[]
    for a,b,i,j in permutations(range(4)):
        if any(m.bit_count()==3 and not (m>>a&m>>b&1)for m in e):continue
        def power(x,y):return M[edges.index(tuple(sorted((x,y))))]-e.count(1<<x|1<<y)
        def triple(x):return -e.count(15-(1<<x))
        v=power(a,i),power(b,i),power(a,j),power(b,j),power(i,j),power(a,b),triple(j),triple(i)
        r,s,t,u,l,f,g,h=v
        score=(min(r,s)<0 and min(t,u)<0,l<0,max(0,-l),sum(abs(z)for z in (r,s,t,u)),v)
        A.append((score,v))
    return min(A)
def assemble():
    T=Counter()
    for c,k,e,M,v in read():
        score,p=conf(e,M)
        T[c,k,p]+=v
    return {x:v for x,v in T.items()if v}
if __name__=='__main__':
    T=assemble();P=sorted(set(p for c,k,p in T))
    print(len(T),len(P),Counter((min(a,b)<0 and min(c,d)<0,e<0) for a,b,c,d,e,f,g,h in P))
    print([p for p in P if min(p[:2])<0 and min(p[2:4])<0])
