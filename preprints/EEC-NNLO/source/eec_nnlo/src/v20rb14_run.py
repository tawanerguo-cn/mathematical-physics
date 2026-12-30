"""Archive the exact contracted polynomial rows, then project the two circles."""
from v20rb14_eval import *
from v20rb14 import data
import json,gzip

def archive(T,label,compiler=exact):
    spec,tbl=compiler(T,True)
    path=root/f'results/v20rb14_{label}.jsonl.gz'
    with gzip.open(path,'wt',encoding='utf8')as fp:
        fp.write(json.dumps(spec)+'\n')
        for k,W in sorted(tbl.items()):
            for i,v in enumerate(W):
                if v:fp.write(json.dumps([*k,i,[[int(p),int(q),int(c)]for (p,q),c in v.terms()]],separators=(',',':'))+'\n')
    print(label,path.stat().st_size,flush=True)

def load(label):
    with gzip.open(root/f'results/v20rb14_{label}.jsonl.gz','rt',encoding='utf8')as fp:
        spec=json.loads(next(fp))
        for i in (0,1):spec[i]=tuple(spec[i])
        table=defaultdict(lambda:[Z]*9)
        for line in fp:
            i,c,a,s,j,t=json.loads(line)
            table[i,c,a,s][j]=ring.from_dict({(p,q):v for p,q,v in t})
    return encode((spec,dict(table)))

if __name__=='__main__':
    import sys
    T=data((138,379)) if '--pair'in sys.argv else data()
    label='same2' if '--pair'in sys.argv else 'same'
    if '--heavy' in sys.argv:
        T=data((54,179));label='heavy'
    if '--make'in sys.argv:archive(T,label)
    if '--run'in sys.argv:
        n,m=(191,235)if '--heavy' in sys.argv else(166,218)
        run(T,lambda T:load(label),transfer,label,configs=((14,'.018',n),(20,'.012',m)),
            checks=((n,'1e-11'),(m,'1e-16')),prefix='v20rb14')
