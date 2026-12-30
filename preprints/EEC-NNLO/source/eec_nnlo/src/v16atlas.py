"""Exact reevaluation of the Newton inequalities on the final parent numerators."""
from v16all import *
from v16group_cover import parents
from v16fan import subdiv
from flint import fmpz_mat
def gather():
    bank=defaultdict(set);stats=Counter()
    for c,k,e,p in parents():
        bank[e].update(tuple(map(int,m)) for m,v in p.terms())
        stats[c]+=1
    print('blocks',stats,len(bank),flush=True)
    return bank
def exact(pair):
    e,mon=pair
    d=audit(pair)
    return d
def verify(args):
    d,r=args
    V=np.array(d['rays']);R=np.array(r);n=V.shape[1]
    # Verify exact nonsingularity and dominance, not using numerical rank decisions
    W=V[R]
    assert len(set(map(tuple,np.sort(R,axis=1))))==len(R)
    dets=[abs(int(fmpz_mat(A).det()))for A in W.tolist()]
    assert min(dets)>0
    for p in factors(d['masks'],False):
        X=np.array(supp(p))
        # A minimum at the sum of the rays is a simultaneous minimum iff the values add
        low=(V@X.T).min(1)
        assert np.all((W.sum(1)@X.T).min(1)==low[R].sum(1))
    F=np.sort(R,axis=1)
    fc=np.concatenate([np.delete(F,i,axis=1)for i in range(n)])
    assert np.all(np.unique(fc,axis=0,return_counts=True)[1]==2)
    d['hist']=dict(sorted(Counter((np.array(d['lower'])[R]<=0).sum(1).tolist()).items()))
    d['cones']=len(r);d['det_max']=max(dets)
    return d
def run():
    import gzip
    start=time.time()
    bank=gather()
    A=json.load(open(root/'results/v16all.json'))
    assert set(bank)<=set(tuple(d['masks']) for d in A)
    with Pool(4) as pool:
        D={tuple(d['masks']):d for d in pool.imap(exact,sorted(bank.items()))}
        print('bounds',time.time()-start,flush=True)
        def jobs():
            with gzip.open(root/'build/fans16.gz','rt')as f:
                for d,L in zip(A,f,strict=True):
                    e=tuple(d['masks'])
                    if e in D:
                        assert d['rays']==D[e]['rays']
                        yield D[e],json.loads(L)
        out=[]
        for i,d in enumerate(pool.imap(verify,jobs())):
            out.append(d)
            if not i%30:print(i,time.time()-start,flush=True)
    assert len(out)==len(bank)
    hist=Counter()
    for d in out:hist.update(d['hist'])
    print('sum',sum(x['cones']for x in out),hist,Counter(x['need']for x in out),max(max(x['slope'])for x in out),min(min(x['lower'])for x in out))
    (root/'results/v16atlas.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':run()
