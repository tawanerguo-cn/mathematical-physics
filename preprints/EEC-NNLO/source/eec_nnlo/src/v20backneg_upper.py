"""Normal forms on measured-soft candidate rays and their soft/collinear overlaps."""
from v20backneg_soft import *
if __name__=='__main__':install(865)
from v20backr1s_mix import oriented,expand
from v20input import save_lines
def profiles():
    tab=json.loads((results/'v20backneg_soft.json').read_text())['rows']
    data=list(getlines('RV'))
    stats=Counter()
    for i,c,j,r,v,f,powers in tab:
        E,M,_=data[i];ext,m,pi=oriented(M,E,r)
        s=(m,tuple(v));s=min(s,(s[0][::-1],s[1][::-1]))
        stats[f,s,tuple(sorted(powers))]+=1
    for w,t in sorted(stats.items()):print(w,t)
def raw():
    src=json.loads((results/'v20backr1s_chi.json').read_text())['rows']
    data=list(getlines('RV'));pending=defaultdict(list)
    cnt=Counter();start=time.monotonic()
    tab=json.loads((results/'v20backneg_soft.json').read_text())['rows']
    for i,c,j,r,v,f,powers in tab:pending[i,c].append(j)
    for ix,((i,c),jj) in enumerate(pending.items()):
        f=object.__new__(ker.Family)
        f.e,f.M,f.rows=data[i]
        sel=[src[j]for j in jj]
        W=np.array([[*w,*v,F]for _,_,r,v,F,K,w in sel],dtype=np.int16).T
        off=np.array([K for _,_,r,v,F,K,w in sel],dtype=np.int16)
        live=defaultdict(list)
        T=f.loop_terms(c)
        while batch:=list(islice(T,4096)):
            p=np.array([(*a,*u,(n-sum(u))//2)for col,j,a,u,n,w in batch],dtype=np.int16)
            k=p@W+off
            for t,j in enumerate(jj):
                live[j].extend((int(k[h,t]),batch[h][1],batch[h][2],batch[h][3],int(p[h,-1]),batch[h][-1])
                               for h in np.flatnonzero(k[:,t]<=0))
        for j in jj:
            i0,chi,r,v,F,K,w=src[j]
            e,M,pi=oriented(f.M,f.e,r)
            Y=[(k,b,[a[pi.index(l)]for l in range(6)],nu,d,y)for k,b,a,nu,d,y in live[j]]
            dmax,P=expand(M,(-1,0,int(F==3)),v,F,Y)
            out=[[tuple(map(int,q[4:])),*map(int,q[1:4]),str(y)]for q,y in P.terms()]
            yield [i,c,j,F,M,e,v,dmax,out]
        if ix%20==0:print(ix,len(pending),round(time.monotonic()-start),usage(),flush=True)
def load():
    with gzip.open(results/'v20backneg_upper.jsonl.gz','rt',encoding='utf8')as file:
        for line in file:yield json.loads(line)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:save_lines(results/'v20backneg_upper.jsonl.gz',raw())
    else:profiles()

