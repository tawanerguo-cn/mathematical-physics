"""Uncontracted numerator audit of possible extra measured-soft poles."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(865)
from v20backr1s_chicure import *
from itertools import islice
import v20kernel as ker
def run():
    src=json.loads((results/'v20backr1s_chi.json').read_text())['rows']
    floor=json.loads((results/'v20backr1s_chifloor.json').read_text())
    data=list(getlines('RV'));pending=defaultdict(list)
    cnt=Counter();start=time.monotonic()
    for j,((i,chi,r,v,F,K,w),val) in enumerate(zip(src,floor)):
        if chi!='-1' or min(r[:2])>=0 or min(val)>0:continue
        E,M,_=data[i]
        if not genuine(E,M,r,v):cnt['refinement']+=1;continue
        cnt['rays']+=1
        for c,t in enumerate(val):
            if t<=0:pending[i,c].append(j)
    output=[]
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
            assert min(t[0]for t in live[j])==floor[j][c]
            powers=vanish(f.M,r,v,F,live[j])
            cnt['active' if powers else 'cancel']+=1
            if powers:output.append([i,c,j,r,v,F,powers])
        if ix%40==0:print(ix,len(pending),round(time.monotonic()-start),cnt,usage(),flush=True)
    print(cnt,output[:4],flush=True)
    note='Individual numerators before Feynman parameter integration. Entries here are possible extra poles only.'
    (results/'v20backneg_soft.json').write_text(json.dumps(dict(scope=note,count=cnt,rows=output),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

