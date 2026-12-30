"""4D physical transverse amplitudes vs reduced exact CDR trace at epsilon=0."""
from v16group_check import *
import rr_all3 as rr
def small(perm,U):
    # Symmetrize over all external labels after an orbit quotient.
    for p in perm:
        w=U[np.ix_(p,p)]
        yield [w[i,j] for i,j in edges]
def physical(p):
    rr.check(p)
    y=[rr.fourq(p[list(o)]) for o in permutations(range(5))]
    g=[rr.gluons(p[list(a)+sorted(set(range(5))-set(a))])for a in edges]
    return (np.mean(y,axis=0)+np.r_[np.mean(g,axis=0),np.zeros(4)])[[0,1,2,3,4,6]]
def compressed(p,tab):
    s=2*rr.b.dot(p[:,None],p[None,:])
    m=np.array(list(small(permutations(range(5)),s)),np.longdouble).T
    d=np.array([[int(mask>>i&mask>>j&1) for i,j in edges]for mask in range(32)])@m
    mon={}
    out=np.zeros((len(cols),120),np.longdouble)
    for (c,e),terms in tab.items():
        t=0
        for key,b in terms:
            if key not in mon:mon[key]=prod(x**int(i)for x,i in zip(m,key)if i)
            t+=mon[key]*float(b)
        out[cols.index(c)]+=t/np.prod(d[list(e)],axis=0)
    return np.array(out.mean(axis=1),float)
def run():
    tab={(c,e):list(p.terms())for c,k,e,p in blocks(False) if k==0}
    rng=np.random.default_rng(26721)
    rows=[]
    for i in range(3):
        p=rr.b.event(rng)
        ref=physical(p)
        a=compressed(p,tab)
        err=abs(a-ref)/(1+abs(ref))
        print(i,ref,a,err,flush=True)
        assert err.max()<5.e-10
        rows.append(dict(p=p.tolist(),transverse=ref.tolist(),reduced=a.tolist(),scaled=err.tolist()))
    (root/'results/v16group_phys.json').write_text(json.dumps(dict(columns=cols,rows=rows),indent=1)+'\n')
if __name__=='__main__':run()
