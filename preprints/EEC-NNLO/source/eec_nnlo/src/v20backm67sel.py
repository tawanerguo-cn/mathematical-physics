"""Single-ray support filter on the true Laplacian-expanded bare RV numerator."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67 import *
from v20backrv_faces import filtered
from v20kernel import raw_loop
from v20input import save_lines
from itertools import groupby
def path(lo,hi):return results/('v20backm67_sel_%d_%d.jsonl.gz'%(lo,hi))
def caps():
    F=json.loads((results/'v20backrv_face.json').read_text(encoding='utf8'))
    assert F['n']==0 and F['threshold']==5
    out=defaultdict(int)
    for i,L in F['inputs']:
        for d,r in L:
            for j in r:out[i,j]=max(out[i,j],d-4)
    return out
def create(lo=0,hi=1016):
    high=caps()
    t0=time.monotonic();counts=Counter();stats=Counter()
    def stream():
        for i,items in groupby(records(),key=lambda t:t[0]):
            if i<lo or i>=hi:continue
            K=list(items);g=[(1,[a[1]])for a in K]
            top=max(high[i,j]for i,j,*a in K)
            a,u,over=filtered(i,g,1-top)
            stats['groups']+=1;stats['input']+=a
            for o,(_,j,m,l,*_)in enumerate(K):
                cap=high[i,j]
                tab=Counter()
                for c,jj,h,v,ell,q in over.get(o,()):
                    if jj<=cap:tab[c,jj,h,v,ell]+=q
                U=[[c,jj,h,v,ell,str(q)]for (c,jj,h,v,ell),q in sorted(tab.items())if q]
                counts[m,l,cap]+=len(U)
                stats['retained']+=len(U)
                stats['rays']+=1
                yield [i,j,m,l,cap,U]
            del over
            if stats['groups']%10==0:gc.collect()
            if stats['groups']%20==0:
                print(i,stats,round(time.monotonic()-t0,2),usage(),flush=True)
    save_lines(path(lo,hi),stream())
    print('final',stats,counts,round(time.monotonic()-t0,2),flush=True)
def read(lo=0,hi=1016):
    with gzip.open(path(lo,hi),'rt',encoding='utf8')as f:
        for line in f:
            i,j,m,l,cap,U=json.loads(line)
            yield i,j,m,l,cap,[(c,jj,tuple(h),tuple(v),ell,Q(q))for c,jj,h,v,ell,q in U]
if __name__=='__main__':create(*map(int,sys.argv[1:]))
