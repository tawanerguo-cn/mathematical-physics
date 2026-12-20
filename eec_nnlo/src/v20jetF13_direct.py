"""Run all p=013 entries without an external denominator in the 02 channel."""
from v20jetF13_triangle import *

def project(T,H):
    K=Set(H)
    x=ring().gens()[0]
    i=K.lookup[fkey(x)]
    j=K.lookup[fkey(1+x)]
    out={}
    for t,v in T.items():
        m=t[i]
        if m<=0:
            acc(out,t,v)
            continue
        for l in range(m+1):
            k=list(t);k[i]=0;k[j]+=l
            acc(out,tuple(k),v*(comb(m,l)*(-1)**(m-l)))
    return {k:z for k,z in out.items()if not iszero(z)}

def calculate(I,J,col,show=False,data=None):
    T=Triangle(I,J)
    H=T.D
    V=T.expression(col,data)
    if not V:return {}
    order=T.order
    since=time.monotonic()
    A=vectors(V,8)
    Z=mzv(7)
    C=Z.base
    for i,j in enumerate(order):
        if j==0:A=project(A,H)
        L=Stage(H,order[i:])
        k=Set(H).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print(j,len(A),L.n,L.s,drop,round(time.monotonic()-since,2),flush=True)
        H,C=L.advance(C,Z,drop)
        A=forward(A,L,show)
    V=sum(A.values(),zero(9,C.nrows()))
    assert not any(V.tolist()[0])
    S=normalise(coefficients(V,C,Z,8),6)
    print(I,J,col,S[1],round(time.monotonic()-since,2),flush=True)
    return {str(i):str(v)for i,v in S.items()if v}
def save(cols=(4,0,1,2),show=False):
    path=results/'v20jetF13_triangle.json'
    table=json.loads(path.read_text(encoding='utf8'))if path.exists()else []
    seen={(tuple(t['I']),tuple(t['J']),t['color'])for t in table}
    for col in cols:
        for I,J in [((13,15),()),((13,15),(13,)),((13,15,15),())]:
            if (I,J,col)in seen:continue
            V=calculate(I,J,col,show)
            if not V:continue
            r=cases(col)[I,(0,1,3),J]
            table.append(dict(I=I,edges=[0,1,3],J=J,color=col,id=r[0][-1],count=len(r),b=V))
            path.write_text(json.dumps(table,indent=1)+'\n',encoding='utf8')
    return table

if __name__=='__main__':
    import sys
    save(tuple(map(int,sys.argv[1:]))or(4,0,1,2),True)
