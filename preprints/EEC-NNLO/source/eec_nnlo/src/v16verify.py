from v16atlas import verify,Pool,root,json,Counter
import gzip
def run():
    A=json.load(open(root/'results/v16all.json'))
    with Pool(5)as pool,gzip.open(root/'build/fans16.gz','rt')as f:
        jobs=((d,json.loads(L))for d,L in zip(A,f,strict=True))
        rows=[]
        for i,d in enumerate(pool.imap(verify,jobs)):
            rows.append({k:d[k]for k in ['masks','cones','hist','det_max']})
            if not i%50:print(i,flush=True)
    C=Counter()
    for d in rows:C.update(d['hist'])
    print(sum(C.values()),C,flush=True)
    (root/'results/v16verify.json').write_text(json.dumps(rows)+'\n')
if __name__=='__main__':run()
