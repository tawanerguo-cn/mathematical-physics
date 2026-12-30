"""Lossless support grouping of 7/15 and 7/15/15 in the open-angle RR cut."""
from v20rfour import degree,group_rows,results,ROOT,Counter,defaultdict,Q,json
import gzip,time,sys
from contextlib import ExitStack
from pathlib import Path
from v20jet4 import series
MASKS=((7,15),(7,15,15))
def place(N,reg=False):
    q=results.parent/'build'/('v20rfseven_'+str(N)+('_reg'if reg else ''))
    q.mkdir(parents=True,exist_ok=True)
    return q
def tag(p,K):
    return 'e'+(''.join(map(str,p)) or 'none')+'_j'+('_'.join(map(str,K)) or 'none')
def cycle(p):return 0 in p and 2 in p
def prepare(N=1,reg=False):
    info={};L={};n=0
    loc=place(N,reg)
    with ExitStack()as stack:
        for idx,(I,J,U)in enumerate(group_rows(N,reg) if N else series()):
            I=tuple(I);J=tuple(J)
            if I not in MASKS:continue
            K=tuple(sorted(set(J)))
            out=defaultdict(list)
            for c,b,X,D,u,v,*r in U:
                p=tuple(i for i,k in enumerate(D)if k<0)
                j=degree(I,J,X)
                assert N<=-j<=2*N
                out[p,c].append([b,X,D,u,v,r[0]if r else 0])
            for (p,c),rows in out.items():
                name=tag(p,K)
                if name not in L:
                    L[name]=stack.enter_context(gzip.open(loc/(name+'.gz'),'wt',compresslevel=1,encoding='utf8'))
                    info[name]=dict(p=p,K=K,cycle=cycle(p),count=0,by_color=Counter())
                info[name]['count']+=len(rows)
                info[name]['by_color'][c]+=len(rows)
                L[name].write(json.dumps([idx,I,J,c,rows],separators=(',',':'))+'\n')
                n+=len(rows)
    w=dict(N=N,analytic=reg,total=n,groups=info)
    if N==1 and not reg:assert n==395986
    (loc/'manifest.json').write_text(json.dumps(w,indent=1)+'\n',encoding='utf8')
    return w
def manifest(N=1,reg=False):
    p=place(N,reg)/'manifest.json'
    return json.loads(p.read_text(encoding='utf8'))if p.exists()else prepare(N,reg)
def read(name,N=1,reg=False):
    with gzip.open(place(N,reg)/(name+'.gz'),'rt',encoding='utf8')as f:
        for line in f:
            i,I,J,c,rows=json.loads(line)
            yield i,tuple(I),tuple(J),c,rows
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 1
    q=prepare(N,'--reg'in sys.argv)
    print(N,q['total'],len(q['groups']),sum(len(r['by_color'])for r in q['groups'].values()),flush=True)

