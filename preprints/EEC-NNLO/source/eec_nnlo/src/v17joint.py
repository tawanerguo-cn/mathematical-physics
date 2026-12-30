"""CDR mixed overlap with invariant support t < m. See derivations/v17joint.md."""
from v13integral import parts,root,json,mp,projection,series,pts,dual,basis,samples,np,names
from functools import lru_cache
edges=((0,1),(0,2),(1,2))
@lru_cache(None)
def moments(b,j,reg):
    # Dirac quark, tagged gluon from quark, tagged g from g, tagged q from g
    u=(1+j)*b
    B=lambda i,k:mp.beta(u+i,b+k)
    q=2*B(1,0)-2*B(1,1)+(1+b)*B(1,2)
    t=2*B(0,1)-2*B(1,1)+(1+b)*B(2,1)
    d=B(0,1)+B(1,0)-2*B(1,1)+B(2,2)
    v=B(1,1)-2*B(2,2)/(1+b)
    return (q-2*reg/b,t-2*reg/u,d-reg*(1/u+1/b),v)
def terms(b,F,N,f,ang,reg=False):
    # multiplied by b^4. Drop the common F k^2.
    def edge(i,j):
        return (N if 2 in (i,j) else 2*F-N,edges.index(tuple(sorted((i,j)))))
    def moment(i,j):
        q,t,d,v=moments(b,j,reg)
        return b*((F-N/2)*q+N*t/2 if i!=2 else N*d+f*v)
    A=B=0
    for i,Q in enumerate([F,F,N]):
        D=moment(i,0)-2*Q*(1-reg)
        M=moment(i,1)/2-moment(i,2)/6
        for d,(l,j) in enumerate(edges):
            c=edge(l,j)[0]
            touched=i in (l,j)
            A+=c*ang(d,d)*(M if touched else moment(i,0)/3)
            B+=c*D*ang(d,-1)
            if reg:continue
            for k in range(3):
                if k==i:continue
                w,r=edge(i,k)
                B+=c*(w-N*(r==d))*ang(d,r)/2
            if touched:B+=c*N*ang(d,d)/4
    return A,B
def value(b,z,fn=None):
    pr=projection(z,-b) if fn is None else fn
    def ang(d,r):return pr(tuple((d==j)+(r==j) for j in range(3)))
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    def eval0(F,N,f):
        return sum([list(terms(b,F,N,f,ang,a)) for a in (False,True)],[])
    data=dual()*mp.matrix([eval0(*map(mp.mpf,v))for v in samples])
    check=(mp.mpf(4)/3,mp.mpf(3),mp.mpf(5)/2)
    pred=mp.matrix([basis(*check)])*data
    assert max(abs(x-y)for x,y in zip(eval0(*check),pred))<mp.mpf('1e-25')
    return [k*k*data[i,j] for j in range(4)for i in range(5)]
def angle(z):
    mp.dps=38;Z=mp.mpf(str(z))
    f=lambda b:value(b,Z)
    a=series(f,18,'.017');v=series(f,22,'.014')
    err=np.max(abs(a-v)/(1+abs(v)))
    M,L,R,S=v.reshape(4,5,5)
    T=float(projection(Z,mp.zero)((0,0,0)))
    x=max(abs((M-L)[:,0]/T-[-4/3,-8/9,-1/9,0,0]))
    y=max(abs((R-S)[:,1]/T-[4,40/9,11/9,-8/9,-4/9]))
    print(z,T,err,x,y,(M-L)[:,0],flush=True)
    assert max(err,x,y)<2e-11
    return dict(T=T,scaled_change=float(err),full=(M-L).tolist(),endpoints_removed=(R-S).tolist(),RR_minus_soft_merge=M.tolist(),hard_merge=L.tolist())
if __name__=='__main__':
    zs=list(pts('v10match'))
    rows={z:angle(z) for z in zs}
    (root/'results/v17joint.json').write_text(json.dumps(dict(scope='Mixed pair+soft projection only. Mapped soft box on hard merge, physical soft box on RR and soft merge. Endpoint terms retained in full. Not the physical EEC.',variable='b=-epsilon',powers=list(range(-4,1)),colors=names,points=rows),indent=1)+'\n')
