"""Rebuild both central partial sums from their group checkpoints."""
from v20rfseven_guard import install
install(880)
from v20backm2_Cx import *
from hashlib import sha256

def check():
    t={}
    for label,ids in [('C',IDS),('Cx',(9,10))]:
        total=defaultdict(int)
        path=results/f'v20backm2_{label}.json'
        d=read(path)
        assert d['indices']==list(ids)and d['stop']==0
        for i in ids:
            if i in IDS:
                a=read(dest(i,0))['terms']
                assert a==read(dest(i,0,True))['terms']
                assert [r for r in a if r[2]<=-2]==read(dest(i,-2))['terms']
                if i in (4,13):a=a+read(edgefile(i))['terms']
            else:
                a=read(file(i,0))['terms']
            for c,n,j,x in a:total[c,n,j]+=sp.sympify(x)
        for c,n,j,x in d['terms']:total[c,n,j]-=sp.sympify(x)
        assert all(sp.expand(v)==0 for v in total.values())
        t[label]=dict(indices=ids,nonzero=len(d['terms']),sha256=sha256(path.read_bytes()).hexdigest())
    t['ray_count']=sum(len(centers()[i][1])for i in (*IDS,9,10))
    t['scope']='partial C. G11 excluded'
    print(t)
    write(results/'v20backm2_C_check.json',t)
if __name__=='__main__':check()
