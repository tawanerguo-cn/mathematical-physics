"""Select the genuine numerator support of mixed measured-soft rays."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_chi import *
from v20input import save_lines
from itertools import islice
import v20kernel as ker

def run():
    src=json.loads((results/'v20backr1s_chi.json').read_text())
    groups=defaultdict(list)
    for j,(i,chi,*r) in enumerate(src['rows']):
        if chi!='-2':groups[i].append(j)
    n=len(src['rows'])
    floor=np.full((n,7),1000)
    t0=time.monotonic();stat=Counter()
    def records():
        for i,ix in sorted(groups.items()):
            e,M,rows=ker.routes('RV')[i]
            f=object.__new__(ker.Family);f.e=e;f.M=M;f.rows=rows
            sel=[src['rows'][j]for j in ix]
            mat=np.array([[*v,*u,F]for _,_,r,u,F,K,v in sel],dtype=np.int16).T
            off=np.array([K for _,_,r,u,F,K,v in sel],dtype=np.int16)
            extra=[(j,q)for j,(q,(_,c,*_))in enumerate(zip(ix,sel))if c not in ('0','-1')]
            for col in sorted({r[-1]for r in rows}):
                T=f.loop_terms(col)
                while True:
                    X=list(islice(T,4000))
                    if not X:break
                    stat['raw']+=len(X)
                    p=np.array([(*a,*u,(n-sum(u))//2)for c,j,a,u,n,w in X],dtype=np.int16)
                    k=p@mat+off
                    floor[ix,col]=np.minimum(floor[ix,col],k.min(axis=0))
                    for j,q in extra:
                        ids=np.flatnonzero(k[:,j]<=0)
                        if not len(ids):continue
                        stat[sel[j][1]]+=len(ids)
                        yield [q,col,[[int(k[h,j]),X[h][1],X[h][2],X[h][3],int(p[h,-1]),str(X[h][-1])]for h in ids]]
            if i%75==0:print(i,round(time.monotonic()-t0,1),stat,flush=True)
    save_lines(results/'v20backr1s_chisel.jsonl.gz',records())
    summary=Counter()
    for i,r in enumerate(src['rows']):
        if min(floor[i])<=0:summary[r[1],int(min(floor[i]))]+=1
    print('selected',stat,summary)
    (results/'v20backr1s_chifloor.json').write_text(json.dumps(floor.tolist(),separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()

