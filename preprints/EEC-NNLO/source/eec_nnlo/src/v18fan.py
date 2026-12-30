from v18scales import *
from v16fan import subdiv
from flint import fmpz_mat
from fractions import Fraction
def shapes(L):
    X=np.array([[int(k==i or k==j)for k in range(2,5)]+[int(m>>i&m>>j&1)for m in L]for i,j in edges])
    B=[X[[i for i,(a,b)in enumerate(edges)if m>>a&m>>b&1]]for m in range(3,31)if m.bit_count()>2 and m&3!=3]
    return X,B
def charts_geom(L):
    X,B=shapes(L)
    V=[]
    from flint import fmpz_mpoly_ctx
    c=fmpz_mpoly_ctx.get(('x','y','w','a','b','c','D'))
    P=[c.from_dict({tuple(map(int,x))+(0,):1 for x in v}) for v in B]
    # Add 0 and each basis vector as one support, restricting the triangulation to the positive orthant
    P.extend(1+g for g in c.gens()[:6])
    for e,x in generate(L):
        y=[next(x[l]-e[i]-e[j]for l,(i,j)in enumerate(edges)if m>>i&m>>j&1 and not any(k!=m and k&m==k and k>>i&k>>j&1 for k in L))for m in L]
        a=e[2:]+tuple(t-max([y[j]for j,g in enumerate(L)if m!=g and m&g==m]+[0])for m,t in zip(L,y))
        assert tuple(X@a)==x
        V.append(a)
    V=np.array(sorted(V));R=subdiv(V,P)
    assert sum(Fraction(abs(int(fmpz_mat(V[row].tolist()).det())),prod(map(int,V[row].sum(1))))for row in R)==1
    for g in B:
        s=(V@g.T).min(1)
        assert np.array_equal((V[R].sum(1)@g.T).min(1),s[R].sum(1))
    return X,V,R
def test():
    H=Counter();R=directions();seen=set()
    for L in charts():
        X,V,F=charts_geom(L)
        labels=[R.index(orbit((0,0)+tuple(map(int,v[:3])),tuple(map(int,X@v))))for v in V]
        for row in F:
            S=tuple(sorted(labels[i]for i in row))
            H[sum(i in (0,1,3,4,7)for i in S)]+=1
            seen.add(S)
    print(H,len(seen),sorted(s for s in seen if sum(i in (0,1,3,4,7) for i in s)>=5)[:12])
if __name__=='__main__':test()
