from v20backgap12_fan import *
def data(k,keys):
    fam=families(k)
    for fs,r in sorted(fam.items(),key=lambda z:(len(z[0]),z[0])):
        if len(fs)<3 or keys and tag(fs)not in keys:continue
        h=H(fs);v=groups(h,r)
        if not v:continue
        floor,tab=v
        g=Geo(h,tab).bounds()
        yield tag(fs),floor,g
def count(g,f):
    out=Counter()
    m=len(g.V)
    total=0
    D=Counter()
    for A,shift in g.support:
        U=A[A[:,-1]<=3]
        w=g.V@U[:,:-1].T+shift[:,None]
        flags=np.array([1<<j for j in range(m)],dtype=np.int64)@(w<=0)
        tags=np.stack([flags,U[:,-1]])
        z,l=np.unique(tags,axis=1,return_counts=True)
        for a,b,c in zip(*z,l):D[int(a),int(b)]+=int(c)
    mat=[sum(1<<int(j)for j in row) for row in g.cones]
    for (a,b),n in D.items():
        for m in mat:
            r=(m&a).bit_count();p=r+int(f<=0)-b
            if p>0:out[p]+=n
    return dict(sorted(out.items()))
if __name__=='__main__':
    install(850)
    for n,f,g in data(int(sys.argv[1]),sys.argv[2:]):print(n,count(g,f),flush=True)
