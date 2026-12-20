"""Verify zero-slope convergence and reverse the two outside integrations on the 3D star."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backm67sum import *
from flint import fmpz_mat
@lru_cache(None)
def star(t,slopes):
    R=Ctx.get(tuple('q'+str(i)for i in range(t)))
    x,y,*aux=R.gens()
    if t==2:forms=(x,y,x+y,1+x+y,1+y)
    else:
        z,=aux
        forms=(x,y,z,x+y,1+x+y,y+z,1+y+z)
    axes=[]
    for v in product((-1,0,1),repeat=t):
        if not any(v):continue
        ds=[];ords=[]
        for f in forms:
            a=[(sum(int(m)*h for m,h in zip(e,v)),tuple(map(int,e)))for e,q in f.terms()]
            w=min(q for q,e in a);ords.append(w)
            T=[e for q,e in a if q==w]
            ds.extend([list(map(lambda i,j:i-j,e,T[0]))for e in T[1:]])
        if ds and fmpz_mat(ds).rank()==t-1 and not sum(w*g for w,g in zip(ords,slopes)):
            axes.append((v,tuple(ords)))
    return R,forms,axes
def verify(t,U,slopes):
    R,forms,axes=star(t,slopes)
    counts=Counter()
    for c,h in sorted({k[:2]for k in U}):
        P={e:u for (col,level,e),u in U.items()if c==col and h==level and u}
        if not P:continue
        for v,q in axes:
            a=min(sum(g*j for g,j in zip(e,q))for e in P)
            if a<=0:
                low=list(map(min,zip(*P)))
                W=sum((p*prod(F**(u-z)for F,u,z in zip(forms,e,low))for e,p in P.items()),R.constant(0))
                if not W:continue
                a=sum(g*j for g,j in zip(low,q))+min(sum(int(g)*i for g,i in zip(e,v))for e,p in W.terms())
            counts[v,a]+=1
    return counts
def main():
    A=plans2()
    target=read_part('periods_0_1016')
    assert target['complete']
    tables={(i,j):q for i,j,m,l,q,y in target['rows']}
    old=Counter();counts=Counter();rows=[];ns=0
    for i,j,m,l,L in iterate():
        if (i,j)not in A:continue
        f,V=mfamily('RV',i);t,w,X,s,Y=A[i,j];S=gammas(Y,w,X.shape[1]-5)
        P=[]
        for n in range(l,1):
            _,_,T=push(f,V,j,L,n,100)
            U,pole=pack_full(T,w,X,s,Y,t,-int(n==0),old)
            counts.update(verify(t,U,S))
            if not U:continue
            v=integral(U,t,S,-int(n==0),reverse=True)
            for (c,h),q in v.items():
                if q:P.append([n,c,h,str(sy.expand(q))])
        assert sorted(P)==sorted(tables[i,j]),(i,j,P,tables[i,j])
        rows.append([i,j,t,len(P)]);ns+=len(P)
        print(i,j,t,len(P),flush=True)
    print('done',len(rows),ns,counts)
    save('_subcheck',dict(rows=rows,compared=ns,zero_slope_orders=[[v,k,c]for (v,k),c in sorted(counts.items())]))
if __name__=='__main__':main()
