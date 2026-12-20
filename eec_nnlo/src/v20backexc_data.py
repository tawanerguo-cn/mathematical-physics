"""The 37 RR faces missed by pure monomial beta chains."""
from v20backbeta import *
def signatures():
    return [(i,tuple(r),n)for i,r,n in load('backbeta_exc')]

def extract():
    ids=set(signatures())
    name=results/'v20backexc_input.jsonl.gz'
    with gzip.GzipFile(name,'wb',compresslevel=2,mtime=0) as out:
        for lo,hi in ((0,330),(330,470),(470,630)):
            with gzip.open(results/f'v20backjet_0_5_5_5_{lo}_{hi}.jsonl.gz','rb')as stream:
                for line in stream:
                    h=json.loads(line.split(b',"rows":',1)[0]+b'}')
                    p=(h['i'],tuple(h['r']),h['order'])
                    if p in ids:
                        out.write(line)
                        ids.remove(p)
    assert not ids,ids

def entries():
    name=results/'v20backexc_input.jsonl.gz'
    if not name.exists():extract()
    with gzip.open(name,'rb')as stream:
        for j,line in enumerate(stream):
            x=json.loads(line)
            assert signatures()[j]==(x['i'],tuple(x['r']),x['order'])
            yield x
def profile():
    for j,x in enumerate(entries()):
        R,p=init(x)
        print(j,x['i'],x['order'],x['cols'],[(c,n,len(y),len(z))for c,n,y,z in x['rows']],flush=True)
        print(' ',list(map(str,p)),flush=True)
        print(' ',str(readpoly(R,x['rows'][0][3]).factor()),flush=True)
if __name__=='__main__':profile()
