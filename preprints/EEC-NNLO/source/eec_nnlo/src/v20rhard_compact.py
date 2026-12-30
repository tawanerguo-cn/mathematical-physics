"""Rational Horner reduction in factors of the remaining positive incidences."""
from v20rhard_tidy import *
@lru_cache(None)
def shifts(keys):
    K=Set(keys)
    choices=[]
    for j,f in enumerate(K.keys):
        if len(f)<2:continue
        p=pp(f);best=None
        # Try a known positive polynomial or a single monomial as summand.
        for g in [q for q in K.keys if len(q)<len(f)and set(q)<=set(f)]+[(u,)for u in f]:
            a=pp(g);b=p-a
            try:
                c1,k1=K.product([(a,1)])
                c2,k2=K.product([(b,1)])
            except KeyError:continue
            if c1!=1 or c2!=1 or k1[j]or k2[j]:continue
            val=(sum(k1)+sum(k2),k1,k2)
            if best is None or val<best:best=val
        if best is not None:
            cost,a,b=best
            x=list(a);y=list(b);x[j]-=1;y[j]-=1
            choices.append((cost,-len(f),j,((1,tuple(x)),(1,tuple(y)))))
    return [(j,S)for m,d,j,S in sorted(choices)]
def shrink(B,keys,d):
    if d==1:return canonical(B,keys)
    if d>4 or not B:return B
    if d>=3 and len(B)<220:return B
    if d<=3:
        for r in sums(keys):
            if len(B)<80:return B
            V=combine_axis(B,r)
            if len(V)<len(B):B=V
    for j,ops in shifts(keys):
        if len(B)<100:break
        X=descend(B,j,ops,max(11*len(B)//10,120))
        if len(X)<len(B):B=X
    if d==2:
        for j,ops in bases(keys):
            if len(B)<75:break
            if len(ops)>3:continue
            V=descend(B,j,ops,max(3*len(B)//2,90))
            if len(V)<len(B):B=V
    return B
def tight(tab,L,N,nc,show=False):
    S,n=transfer(tab,L,N,nc,show,shrink)
    if len(S)>200 and len(L.order)<=6:S=shrink(S,Set(L.outconn).keys,len(L.order)-1)
    return S,n
if __name__=='__main__':
    keys=list(map(int,sys.argv[1:]))or [445,440]
    R,I=prepare(keys)
    for k in keys:
        z=compute(k,R[k],I[k],True,tight)
        ref=json.loads(path(k).read_bytes())
        assert z['b']==ref['b']
        print('matched',k,z['seconds'],ref['seconds'],flush=True)
