"""Energy Euler identity removing J=x+r or its complement from the four-cycle."""
from v20cycleforest import record
from v20lastpath import search0
from v20cycleface import *
from v20cyclecut import keys
class Extra(Cycle):
    def derivative(self,X,j,k):
        t=Rat([0,1])
        M=[X[2]+1+2*t,X[3]+1+2*t,1+t-self.n,-5-8*t]
        A={(0,0,0,1,0):Rat([1])}
        for i in [0]*j+[1]*k:
            B=defaultdict(Rat)
            for m,g in A.items():
                for a in (i,2,3):
                    u=list(m);u[a]+=1
                    B[tuple(u)]+=g*(M[a]-m[a])
            A=B
        return A
def partition(key,c):
    (mask,),data=orient(key,c)
    assert key[0]==(13,15)
    assert mask in (5,10)
    sign=1 if mask==5 else -1
    pair=0 if mask==5 else 1
    a=lambda X:2+X[pair]+X[pair+2]
    vals=sorted(set(a(X)for n,X,D,v,i in data))
    assert min(vals)>0
    G=prod((Poly([z,4])for z in vals),start=Poly([1]))
    T=defaultdict(lambda:defaultdict(Q))
    for n,X,D,v,idx in data:
        t=G//Poly([a(X),4])
        assert t*Poly([a(X),4])==G
        def put(k,X,D,P):
            for j,z in enumerate(P.coeffs()):
                if z:T[k][n+j,X,D]+=z*v
        put(((13,15),(0,3,4),()),X,D,t*Poly([5,8]))
        for i,I in [(0,(13,13,15)),(0,(13,15,15)),(3,(13,15,15))]:
            A=tuple(v+int(l in ang[i])for l,v in enumerate(X))
            B=tuple(v+int(l==i)for l,v in enumerate(D))
            p=tuple(j for j,m in enumerate(B)if m<0)
            put((I,p,(mask,)),A,B,t*(sign if i==0 else -sign))
    return G,{k:[(n,x,d,v,idx)for (n,x,d),v in M.items() if v]for k,M in T.items()}
def final_forest(k,c,L,show=False):
    if k[2]!=(10,):return record(k,c,L,show)
    from v20jthirteen import FractionChart,RatioFraction,integral,audit0
    I,p,J=k
    if p==(0,4):
        L=[(n,(x,y,s,r),(b,a,d,v,e),q,i)for n,(x,y,r,s),(a,b,v,d,e),q,i in L]
        T=RatioFraction(I,(1,4),(6,))
        order=(11,3,0,4,8,1)
    else:
        assert p==(3,4)
        T=FractionChart(*k)
        order=(2,11,0,4,10,1)
    D,E=T.lean(T.expression(c,L))
    audit=audit0(D,E,order)
    rows=[v for v in search0(D,T.vars) if v[5]==order and not v[0]]
    assert rows,(k,order)
    Y=integral(D,{c:E},order,bool(rows[0][2]),show)[c]
    return dict(I=I,p=p,J=J,terms=len(L),order=order,chart=type(T).__name__,
                rays=audit['rays'],b={str(i):str(z)for i,z in Y.items()if z})
def cyc(L,show=False):
    S=Extra((13,15),())
    order=(2,6,4,0,7,3,8)
    E=S.expression(L)
    rays=audit(S.D,E,order,show)
    assert all(n or m>0 or r==[0,0,0,0,0,1,0] and not m for r,n,m in rays)
    D,A=face(S,E)
    out=evaluate_face(D,A,show=show)
    assert not any(out[0].values())
    print('face',out[1][-4],flush=True)
    V=normalise(action(S.D,vectors(E,9),order,mzv(8),9,show),7)
    return {str(i):str(sy.expand(v+out[1][i]))for i,v in V.items()if v or out[1][i]}
def run(i,c,show=True,partial=False):
    ctx.cap=16
    k=keys[i];L=cases(c)[k]
    if not L:return
    G,tab=partition(k,c)
    path=results/f'v20cycleeuler_{L[0][-1]}_{c}.json'
    A=json.loads(path.read_text(encoding='utf8'))if path.exists()else dict(id=L[0][-1],I=k[0],edges=k[1],J=k[2],
        color=c,count=len(L),rows={},denom=list(map(str,G.coeffs())))
    for m,V in sorted(tab.items(),key=lambda t:len(t[0][1])):
        if str(m)in A['rows']:continue
        if i==1 and m[2]:
            if not partial:
                name='edge10f' if m[1]==(3,4)else 'edge10x'
                if name not in A['rows']:
                    src=json.loads((results/f'v20{name}.json').read_text(encoding='utf8'))
                    A['rows'][name]=dict(b=src['colors'][str(c)]['b'],source='v20'+name,
                        count=sum(len(v)for q,v in tab.items()if q[1]==m[1]))
            continue
        print('next',m,len(V),flush=True)
        entry=dict(b=cyc(V,show),count=len(V))if not m[2]else final_forest(m,c,V,show)
        A['rows'][str(m)]=entry
        path.write_text(json.dumps(A,indent=2)+'\n',encoding='utf8')
        gc.collect()
    if partial:return A
    R=1/Rat(G.coeffs())
    target=defaultdict(int)
    for v in A['rows'].values():
        for h,a in v['b'].items():
            for j in range(2-int(h)):
                target[int(h)+j]+=sy.sympify(a)*sy.Rational(str(R[j]))
    A['b']={str(j):str(sy.expand(v)) for j,v in sorted(target.items())if sy.expand(v)}
    path.write_text(json.dumps(A,indent=2)+'\n',encoding='utf8')
    print(A['b'],flush=True)
    return A
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:run(*map(int,arg.split('-')))
