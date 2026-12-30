"""Evaluate the 1+4 table without multivariate polynomial division at a convergent dimension."""
from v18answer import *
def original():
    t=Counter()
    for (c,k,e),p in raw().items():
        A,B=components(e)
        if len(A)!=1:continue
        assert A==(4,)
        for m,v in p.terms():
            M=list(map(int,m))
            assert sum(M[i]for i,(x,y)in enumerate(edges)if y==4)==1
            j=next(x for i,(x,y)in enumerate(edges)if y==4 and M[i])
            M[edges.index((j,4))]=0
            for i in range(4):
                if i==j:continue
                ix=edges.index(tuple(sorted((i,j))))
                M[ix]+=1
                arg=conf(e,M)[1]
                t[c,k,arg]+=v/2
                M[ix]-=1
    return {key:x for key,x in t.items()if x}
def run():
    t=original();s=assemble();mp.dps=44;ctx.prec=304;h=mp.mpf('3.23')
    print(len(t),len(set(k[2] for k in t)),flush=True)
    a=scalar(h,t,184);b=scalar(h,s,184)
    err={c:abs(x/b[c]-1)for c,x in a.items()}
    print(err,flush=True)
    assert max(err.values())<mp.mpf('1.e-25')
    (root/'results/v18rawcheck.json').write_text(json.dumps(dict(h=h,raw=len(t),values=a,relative=err),default=str,indent=1)+'\n')
if __name__=='__main__':run()
