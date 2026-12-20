"""Test absolute convergence on every incident ray after quotient projection."""
from v17beta import *
from flint import fmpq_mat
def read(label):
    return {tuple(e):L for e,L in json.load(gzip.open(root/f'results/v17{label}.json.gz'))}
def audit():
    A=[read(k)for k in ('res','q')]
    log=Counter();steps=Counter()
    with gzip.open(root/'results/v16fans.json.gz','rt')as f:
        for d,line in zip(json.load(open(root/'results/v16all.json')),f,strict=True):
            e=tuple(d['masks']);L=[(j,*v)for j,D in enumerate(A)for v in D.get(e,[])if v[2]]
            if not L:continue
            V=np.array(d['rays']);R=np.array(json.loads(line));n=V.shape[1]
            for j,ids,free,M in L:
                inc=R[np.isin(R,ids).sum(1)==len(ids)]
                assert len(inc)
                rest=sorted(set(inc.ravel())-set(ids))
                H=fmpq_mat(np.vstack([V[ids],np.eye(n,dtype=int)[free]]).tolist())
                W=fmpq_mat(V[rest].tolist())*H.inv()
                W=W*W.numer_denom()[1]
                W=np.array([list(map(int,row[len(ids):]))for row in W.tolist()])
                for c,(N,F)in M.items():
                    def val(f):
                        return np.min(W@np.array([m[:-1]for m,v in f]).T,1)
                    u=val(N)-sum(i*val(P)for P,i in F)
                    log[j,len(ids),c]+=1
                    steps[j]+=len(inc)
                    if min(u)<=0:print('FAIL',j,e,ids,c,min(u),flush=True)
                    assert min(u)>0
    print(log,steps,flush=True)
    return dict(nonzero={str(k):v for k,v in log.items()},incident=[steps[i] for i in range(2)])
if __name__=='__main__':audit()
