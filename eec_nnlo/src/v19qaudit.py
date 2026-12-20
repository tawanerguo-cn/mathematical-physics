from v17star import *
def dimension(d,R,ids,free):
    V=np.array(d['rays']);n=V.shape[1]
    inc=R[np.isin(R,ids).sum(1)==len(ids)]
    rest=sorted(set(inc.ravel())-set(ids))
    H=fmpq_mat(np.vstack([V[ids],np.eye(n,dtype=int)[free]]).tolist())
    W=fmpq_mat(V[rest].tolist())*H.inv();q=int(W.numer_denom()[1])
    W=np.array([list(map(int,row[len(ids):]))for row in (W*q).tolist()])
    return rest,W,q
def degrees(N,D,W):
    def val(f):
        return np.min(W@np.array([m[:-1]for m,v in f]).T,1)
    return val(N)-sum(i*val(P)for P,i in D)
def readall(sample=False):
    import zlib
    f0=open(root/('results/v19qsample.json.gz' if sample else 'build/v19qface.json.gz'),'rb')
    obj=zlib.decompressobj(31)
    raw='';dec=json.JSONDecoder()
    def take():
        nonlocal raw
        while True:
            if raw:
                try:
                    row,i=dec.raw_decode(raw,raw.index('[[',0,4))
                    raw=raw[i:]
                    return row
                except ValueError:pass
            if obj.eof:return None,None
            chunk=f0.read(1000000)
            if not chunk:
                raise ValueError('truncated face table')
            raw+=obj.decompress(chunk).decode()
    raw=' ' # cut topmost [
    raw=obj.decompress(f0.read(1000000)).decode()[1:]
    key,L=take()
    with gzip.open(root/'results/v16fans.json.gz','rt')as f:
        for d,line in zip(json.load(open(root/'results/v16all.json')),f,strict=True):
            e=tuple(d['masks'])
            if e!=tuple(key):continue
            if L:yield e,d,np.array(json.loads(line)),L
            key,L=take()
            if key is None:return
    raise AssertionError('missing face')
def run():
    H=Counter();K=Counter();count=0
    for e,d,R,L in readall():
        count+=1
        if count%30==0:print(count,H,flush=True)
        for ids,free,M in L:
            if not M:continue
            rest,W,q=dimension(d,R,ids,free)
            for c,(N,D) in M.items():
                U=degrees(N,D,W)
                H[len(ids),c.startswith('lead'),int(min(U)),int(sum(U<=0))]+=1
                if min(U)<=0:
                    for w in W[U<=0]:K[q,max(abs(w)),min(abs(w[w!=0]))]+=1
    print(H);print(K)
    (root/'results/v19qaudit.json').write_text(json.dumps({str(k):int(v)for k,v in H.items()})+'\n')
if __name__=='__main__':run()
