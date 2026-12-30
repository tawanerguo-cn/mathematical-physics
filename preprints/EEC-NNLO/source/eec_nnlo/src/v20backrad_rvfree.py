"""Extract the RV, m=2, double poles of the ordered gap transform."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rv import *
from itertools import islice

def freeplans(e,M):
    for ii,H in enumerate(permM(M)):
        a0,ext=shift(e,L[ii])
        E0=tuple(map(int,DD[0]*0+sum((np.array(deg(*ends(u)))for u in ext),0)))
        for u in (0,1,2):
            if u==1 and ii:continue
            F=tuple((i,j,f)for i,j,f,d in chord(H)if not any(d[:u]+d[u+1:]))
            if not F or min(E0[:u]+E0[u+1:])<1:continue
            yield a0,ext,H,u,F,E0
def select():
    import v20kernel as ker
    t0=time.monotonic()
    cnt=Counter();tab=Counter()
    def records():
        for i,(e,M,R) in enumerate(getlines('RV')):
            plan=list(freeplans(e,tuple(M)))
            if not plan:continue
            f=ker.family('RV',i)
            for col in sorted(set(a[-1]for a in f.rows)):
                T=(v for v in f.loop_terms(col)if v[1]<=1)
                while True:
                    X=list(islice(T,6000))
                    if not X:break
                    cnt['raw']+=len(X)
                    m0=np.array([row[2]for row in X],dtype=np.int16)
                    x0=np.array([row[3]for row in X],dtype=np.int16)
                    l0=np.array([row[4]for row in X],dtype=np.int16)
                    lap=(l0-x0.sum(1))//2
                    for j,(a,ext,H,u,F,D) in enumerate(plan):
                        R0=m0[:,a]
                        r=np.array(D)-1-R0@DD
                        idx=np.flatnonzero((r[:,[k for k in range(3)if k!=u]]>=0).all(axis=1))
                        if not len(idx):continue
                        cnt[u]+=len(idx)
                        Y=[]
                        for k in idx:
                            d=tuple(map(int,r[k]));tab[u,d]+=1
                            Y.append([d,int(lap[k]),list(map(int,R0[k])),X[k][3],X[k][1],str(X[k][5])])
                        yield [i,j,col,Y]
            if i%75==0:print(i,round(time.monotonic()-t0),dict(cnt),flush=True)
    save_lines(results/'v20backrad_rvfree.jsonl.gz',records())
    print('full',cnt,len(tab))
if __name__=='__main__':select()
