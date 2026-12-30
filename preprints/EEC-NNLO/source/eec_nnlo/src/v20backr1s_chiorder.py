"""Maximum pole order in chi, allowing all nonnegative integer Taylor shifts."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_chi import *

@cache
def fan(M,chart,extra):
    H,U,F,m,Q,K=geometry(M,chart)
    p=[np.unique(x,axis=0)for x in (U,F,*[m[j]for j in extra])]
    eye=np.eye(len(p),dtype=np.int64)
    rows=np.vstack([np.c_[P,np.tile(eye[i],(len(P),1))]for i,P in enumerate(p)]+[
        np.c_[H[:3],np.zeros((3,len(p)),dtype=np.int64)]])
    W=dd(rows);n=H.shape[0]
    W=W[np.any(W[:,:n],axis=1)]
    R=W[:,:n]
    t=[R@P.T for P in p]
    assert np.array_equal(W[:,n:],-np.stack([z.min(1)for z in t],axis=1))
    v=R@np.array(U).T
    v-=np.min(v,axis=1,keepdims=True)
    F0=t[1].min(1)-2*t[0].min(1)
    rate=R@Q
    base=R@K+v.sum(1)-(len(M)-2)*F0
    val=np.stack([(R@np.array(m[j]).T).min(1)for j in masks],axis=1)
    return R,v,F0,rate,base,val,[z==z.min(axis=1,keepdims=True)for z in t]

def search(R,indices,allow,t,K):
    seen=[]
    for ids in combinations(indices,K):
        M=R[list(ids)]
        if int(fmpz_mat(M.tolist()).rank())<K:continue
        common=[np.all(s[list(ids)],axis=0)for s in t]
        if not all(np.any(u)for u in common):continue
        same=np.all((R[:,:3]==0)|np.any(M[:,:3]!=0,axis=0),axis=1)
        for s,u in zip(t,common):same&=np.all(s[:,u],axis=1)
        if np.all(allow[same]):seen.append(M.tolist())
    return seen
def run():
    bad=[];count=Counter();tm=time.monotonic()
    for i,(E,U,_)in enumerate(getlines('RV')):
        for chart in product((0,1),repeat=3):
            R,v,f,r,base,val,S=fan(tuple(U),chart,tuple(j for j in (7,11)if j in E))
            integer=base-sum((val[:,masks.index(j)]for j in E),0)
            assert np.all(integer[(r==0)&(f==0)]>0)
            for u,v,maxord in ((0,1,3),(-1,1,3),(-2,1,1),(-1,2,3),(-1,3,1),(-2,3,1),(-1,4,3)):
                allow=(r*u+f*v==0)&(r>0)&(integer<=0)
                J=np.flatnonzero(allow)
                if len(J)<=maxord:continue
                H=search(R,J,allow,S,maxord+1)
                count[str(Fraction(u,v)),len(H)>0]+=1
                if H:bad.append((i,chart,str(Fraction(u,v)),H))
        if i%250==0:print('tested',i,count,round(time.monotonic()-tm),flush=True)
    print('bad',len(bad),bad[:3])
    out=dict(count=[[*k,n]for k,n in count.items()],bad=bad)
    (results/'v20backr1s_chiorder.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
