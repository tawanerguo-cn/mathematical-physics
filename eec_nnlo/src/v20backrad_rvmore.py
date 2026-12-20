"""Supplement high b rows for the RV rapidity-gap calculation."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rvfree import *
import gzip
def select():
    import v20kernel as ker
    t0=time.monotonic()
    cnt=Counter()
    def records():
        for i,(e,M,R) in enumerate(getlines('RV')):
            plans=[list(freeplans(e,tuple(M))),list(bymask(e,tuple(M)))]
            if not any(plans):continue
            f=ker.family('RV',i)
            for col in sorted(set(a[-1]for a in f.rows)):
                T=(v for v in f.loop_terms(col)if 2<=v[1]<=4)
                while True:
                    X=list(islice(T,6000))
                    if not X:break
                    cnt['raw']+=len(X)
                    m0=np.array([row[2]for row in X],dtype=np.int16)
                    x0=np.array([row[3]for row in X],dtype=np.int16)
                    l0=np.array([row[4]for row in X],dtype=np.int16)
                    b0=np.array([row[1]for row in X],dtype=np.int16)
                    lap=(l0-x0.sum(1))//2
                    for typ,plan in enumerate(plans):
                        for j,(a,ext,H,u,*aux,D) in enumerate(plan):
                            R0=m0[:,a]
                            r=np.array(D)-1-R0@DD
                            if not typ:
                                idx=np.flatnonzero((r[:,[k for k in range(3)if k!=u]]>=0).all(axis=1))
                            else:
                                U,S,B=aux
                                r-=x0@np.array(U)+(u-2)*lap[:,None]
                                idx=np.flatnonzero((r>=0).all(axis=1)&(b0==3))
                            if not len(idx):continue
                            cnt[typ]+=len(idx);Y=[]
                            for k in idx:
                                d=tuple(map(int,r[k]))
                                Y.append([d,int(lap[k]),list(map(int,R0[k])),X[k][3],X[k][1],str(X[k][5])])
                            yield [typ,i,j,col,Y]
            if i%75==0:print(i,round(time.monotonic()-t0),dict(cnt),flush=True)
    save_lines(results/'v20backrad_rvmore.jsonl.gz',records())
    print('full',cnt)
def allrows(typ):
    stamp='sel'if typ else 'free'
    with gzip.open(results/f'v20backrad_rv{stamp}.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:yield json.loads(line)
    with gzip.open(results/'v20backrad_rvmore.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            if line[1]==str(typ):yield json.loads(line)[1:]
if __name__=='__main__':select()
