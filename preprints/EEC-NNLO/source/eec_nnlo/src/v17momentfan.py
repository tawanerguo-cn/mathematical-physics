"""Check whether C-parameter integration introduces extra divergent directions."""
from v16all import *
from v16atlas import gather
def extended(ext,src):
    # v=z/(1-z), drop the previous angular indeterminate after replacing K
    F=factors(ext,src);n=len(set(ext))+3
    X=F[0].context()
    Z=ctx.get(tuple('a'+str(j)for j in range(len(X.gens())+1)))
    g=Z.gens();v=g[n]
    args=list(g[:n]+g[n+1:-1])
    A=[f.compose(*args,Z.constant(0))for f in F[:3]]
    K=F[3]
    return A+[K.compose(*args,Z.constant(0))+v*K.compose(*args,Z.constant(1)),1+v]
def check(job):
    e,raw,compressed=job
    B=extended(e,False);P=extended(e,True)
    V=np.array(rays(B),int)
    U=np.stack([(V@np.array(supp(f)).T).min(1)for f in B],axis=1)
    E=V@np.array([1,1,3]+[e.count(i)for i in sorted(set(e))]+[2])+U@np.array([-1,-3,2,-3,-1])
    S=V@np.array([1,1,2]+[0]*len(set(e))+[1])+U@np.array([-3,-4,1,-2,0])
    cost=zerojets(P[:4],V,U[:,:4])
    @lru_cache(None)
    def dp(x):
        if not any(x):return np.zeros(len(V),int)
        return np.min([v+dp(tuple(i-j for i,j in zip(x,s)))for s,v in cost.items() if all(i>=j for i,j in zip(x,s))],axis=0)
    def info(M):
        A=E+np.min([dp(m)for m in M],axis=0)
        return [[w.tolist(),int(a),int(b)]for w,a,b in zip(V,A,S)if a<=0 or b<0]
    return e,len(V),info(raw),info(compressed)if compressed else []
def run():
    A=group();B=gather()
    D=[{tuple(d['masks']):d for d in json.load(open(root/f'results/v16{k}.json'))}for k in ('all','atlas')]
    out=[];add=[Counter(),Counter()]
    with Pool(4)as pool:
        for i,(e,n,R,C)in enumerate(pool.imap(check,[(e,M,B.get(e))for e,M in sorted(A.items())])):
            h=[]
            for j,L in enumerate((R,C)):
                u=D[j].get(e)
                if u:
                    old=sorted((a,l,s)for a,l,s in zip(u['rays'],u['lower'],u['slope'])if l<=0)
                    assert sorted((v[:-1],l,s)for v,l,s in L if not v[-1])==old
                J=[row for row in L if row[0][-1]]
                add[j].update((a[-1],l,s)for a,l,s in J)
                h.append(J)
            out.append([e,n,*h])
            if i%80==0:print(i,add,flush=True)
    print(sum(k for e,k,*_ in out),add)
    (root/'results/v17momentfan.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':run()
