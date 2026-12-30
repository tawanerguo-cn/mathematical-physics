from v16atlas import *
import gzip
def refine(args):
    d,mon,sets=args
    V=np.array(d['rays']);e=d['masks'];P=factors(e);P0=factors(e,False)
    U=np.array([V[list(s)].sum(0) for s in sets])
    W=np.vstack([V,U])
    B=np.stack([(W@np.array(supp(f)).T).min(1)for f in P0],axis=1)
    E=W@np.array([1,1,3]+[e.count(x)for x in sorted(set(e))])+B@np.array([-1,-3,2,-3])
    cost=zerojets(P,W,B)
    @lru_cache(None)
    def dp(x):
        if not any(x):return np.zeros(len(W),int)
        return np.min([v+dp(tuple(i-j for i,j in zip(x,s)))for s,v in cost.items() if all(i>=j for i,j in zip(x,s))],axis=0)
    A=E+np.array([dp(m) for m in mon])
    good=[]
    for j,s in enumerate(sets):
        ids=np.where((A[:,len(V)+j]<=0)&(A[:,list(s)].max(1)<=0))[0]
        if len(ids):good.append((s,[''.join(map(str,mon[i]))for i in ids]))
    return e,len(sets),good
def jobs(bank):
    D={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    with gzip.open(root/'results/v16fans.json.gz','rt') as f:
        for d,L in zip(json.load(open(root/'results/v16all.json')),f,strict=True):
            e=tuple(d['masks'])
            if e not in D:continue
            a=D[e]
            if sum(j<=0 for j in a['lower'])<3:continue
            S=set()
            for r in json.loads(L):
                I=sorted(j for j in r if a['lower'][j]<=0)
                for m in range(3,len(I)+1):S.update(combinations(I,m))
            if S:yield a,sorted(bank[e]),sorted(S)
if __name__=='__main__':
    bank=group()
    with Pool(4)as pool:L=list(pool.imap(refine,jobs(bank)))
    print(len(L),sum(d for e,d,s in L),Counter(len(a)for e,d,s in L for a,m in s),sum(len(m)for e,d,s in L for a,m in s))
    (root/'results/v17third.json').write_text(json.dumps(L)+'\n')
