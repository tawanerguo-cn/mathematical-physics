"""Independent event checks before and after orbit and denominator reduction."""
import numpy as np
from scipy.sparse import coo_matrix
from v16group import *
from itertools import combinations
def raw():
    for src in ('RRg','RRi','RRq','RRs'):
        yield from rrblocks(src)
cols=['FFF','FFA','FAA','FFf','FAf','S']
P=65521
@lru_cache(None)
def mod(x):
    return int(x.p)*pow(int(x.q),-1,P)%P
def mod_eval(rows,u,measured=False):
    perm=[p for p in permutations(range(5)) if not measured or set(p[:2])=={0,1}]
    s=u[:,np.array([[edges.index(tuple(sorted([p[i],p[j]])))for i,j in edges]for p in perm])].reshape(-1,10).T
    d=np.array([[int(mask>>i&mask>>j&1) for i,j in edges]for mask in range(32)])@s%P
    d[0]=1
    assert np.all(d[3:][[m.bit_count()>1 for m in range(3,32)]])
    d=np.array([[pow(int(x),-1,P)if x else 0 for x in r]for r in d])
    cc=[];ee=[];coef=[];allmons={};i=[];j=[];v=[]
    for n,(c,k,E,p) in enumerate(rows):
        cc.append(cols.index(c));ee.append(tuple(E)+(0,)*(6-len(E)))
        coef.append(list(k.coeffs()) if hasattr(k,'coeffs')else [Q(0)]*k+[Q(1)])
        for m,b in p.terms():
            i.append(n);j.append(allmons.setdefault(m,len(allmons)));v.append(mod(b))
    M=coo_matrix((v,(i,j)),shape=(len(cc),len(allmons))).tocsr()
    U=1
    for a,r in zip(np.array(list(allmons),int).T,s):
        U=(U*np.array([r**0,r,r*r%P,r*r*r%P,(r*r%P)**2%P])[a])%P
    values=M@U%P
    for a in np.array(ee).T:values=values*d[a]%P
    out=np.zeros((len(cols),5,len(cc)),np.int64)
    for n,(c,l)in enumerate(zip(cc,coef)):out[c,:len(l),n]=list(map(mod,l))
    return ((out@values%P).reshape(len(cols),5,len(u),-1).sum(-1)*pow(12,-1,P))%P
def main():
    u=np.random.default_rng(16041).integers(1,700,size=(3,10))
    r=mod_eval(raw(),u)
    print('raw',r[:,:,0],flush=True)
    for t in [False,True]:
        h=mod_eval(blocks(t),u,t)
        print(t,np.max(abs(h-r)),flush=True)
        assert np.array_equal(h,r)
    obj=dict(prime=P,samples=u.tolist(),colors=cols,eps=list(range(5)),symmetrized=r.tolist())
    (root/'results/v16group_check.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':main()
