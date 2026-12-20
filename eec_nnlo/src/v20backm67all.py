"""Rebuild the entire untruncated b polynomial on all 295 negative Mellin rays."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67sel import *
from v20backrv_faces import tests
from itertools import islice
rawpath=results/'v20backm67_full.jsonl.gz'
def select():
    t0=time.monotonic();ct=Counter();hist=Counter();startrows=read()
    def stream():
        for i,Q0 in groupby(records(),key=lambda t:t[0]):
            W=list(Q0);g=[(1,[j])for _,j,*_ in W]
            f,V=mfamily('RV',i)
            base,B,cost,mask=tests(f,V,g,source(f))
            lines=[Counter()for r in W]
            for col in sorted(set(row[-1]for row in f.rows)):
                gen=f.loop_terms(col)
                while True:
                    rows=list(islice(gen,4000))
                    if not rows:break
                    hist.update(q[1]for q in rows)
                    J=np.stack([cost(t[2])for t in rows])
                    L=np.array([(*v,h)for c,r,m,v,h,q in rows],dtype=np.int64)
                    allowed=(J+base+L@B.T).T
                    for p,(_,k)in enumerate(mask):
                        for o in np.flatnonzero(allowed[k]<=0):
                            q=rows[o]
                            lines[p][q[:-1]]+=q[-1]
            for (i,j,m,l,*args),U in zip(W,lines):
                M={x:y for x,y in U.items()if y}
                i0,j0,m0,l0,h0,O=next(startrows)
                assert (i,j,m,l)==(i0,j0,m0,l0)
                assert {k:q for k,q in M.items()if k[1]<=h0}=={a[:-1]:a[-1]for a in O}
                ct['old']+=len(O);ct['new']+=len(M);ct['rays']+=1
                yield [i,j,m,l,[[c,r,h,v,ell,str(q)]for (c,r,h,v,ell),q in sorted(M.items())]]
            cost.cache_clear()
            ct['groups']+=1
            if ct['groups']%12==0:gc.collect()
            if ct['groups']%20==0:print(i,ct,round(time.monotonic()-t0,1),usage(),flush=True)
    save_lines(rawpath,stream())
    assert ct['rays']==295 and ct['groups']==189 and ct['old']==253101
    save('_full_count',dict(summary=ct,degree=hist))
    print(ct,hist,flush=True)
def iterate():
    with gzip.open(rawpath,'rt',encoding='utf8')as f:
        for line in f:
            i,j,m,l,T=json.loads(line)
            yield i,j,m,l,[(c,h,tuple(v),tuple(w),p,Q(q))for c,h,v,w,p,q in T]
if __name__=='__main__':select()
