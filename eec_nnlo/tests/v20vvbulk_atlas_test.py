"""Independent polynomial test of all 722 source rows and reduced Beta factors at D=10."""
from v20vvbulk_atlas import *
from v20vvbulk_cube_build import factor22
from v4loop import poch
B=3;D=4+2*B
samples=[2,3,5,7,11,13]
s=[Q(q,sum(samples))for q in samples]
mass10=[sum(s[i]for i in mass(m))for m in masks]
def params(k):
    if k in paired:return [Q(1,3),Q(2,3),Q(2,5),Q(3,5)]
    n=len(k)+1
    return [Q(i+1,n*(n+1)//2)for i in range(n)]
@cache
def actions(M):
    k=tuple((a^b).bit_count()for a,b in zip(M,M[1:]))
    k=min(k,k[::-1])
    K=chain(k);N=len(K)
    ans=[]
    for p in permutations(range(4)):
        A=tuple(perm(m,p)for m in M)
        if A!=K and reflect(A)!=K:continue
        y=[mass10[i]for i in mapperm(p)]
        a=params(k)
        t=Poly([0,1]);eta=Poly([1,-1])
        if k in paired:a=[v*(t if i<2 else eta)for i,v in enumerate(a)]
        else:a=[Poly([v])for v in a]
        if A!=K:a=a[::-1]
        def inv(m):
            return sum((y[j]for j in mass(m)),Q(0))
        F=sum(a[i]*a[j]*inv(M[i]^M[j])for i,j in combinations(range(N),2))
        U=sum(d*inv(m)for d,m in zip(a,M))-F
        V=[-sum((y[l]*d for l,(i,j)in enumerate(edges)if x in (i,j)for d,m in zip(a,M)
                   if m>>(i+j-x)&1),Poly([]))for x in range(4)]
        def builder(U,V,F):
            @cache
            def moment(E,m=0):
                e,*q=E
                u=N-2-m
                val=U**e*prod(v**j for v,j in zip(V,q))*F**(B-u)*Q(poch(-B,u))
                if e:val+=e*(e-1+D//2+sum(q))*moment((e-1,*q),m+1)/(m+1)
                for j,(l,r)in enumerate(edges):
                    if q[l] and q[r]:
                        h=q.copy();h[l]-=1;h[r]-=1
                        val+=y_local[j]*q[l]*q[r]*moment((e,*h),m+1)/(m+1)
                return val
            y_local=tuple(y)
            return moment
        ans.append((y,builder(U,V,F)))
    return ans
def originals():
    totals=defaultdict(Poly);seen=Counter()
    for src,i,col,ext,M,tt,k,scale in connected():
        k=min(k,k[::-1])
        if k not in family:continue
        seen[k]+=1
        parsed=defaultdict(Q)
        for term in tt:
            w,d,e,E=unpack(term)
            parsed[e,E]+=w*D**d
        for y,op in actions(tuple(M)):
            q=scale/4/prod(y[masks.index(i)]for i in ext if i!=15)
            coeff=defaultdict(Q)
            for (e,E),v in parsed.items():
                if v:coeff[E]+=v*prod(x**j for x,j in zip(y,e)if j)
            for E,v in coeff.items():
                if v:totals[k,col]-=op(E)*v*q
    assert sum(seen.values())==722
    return totals
def main():
    start=time.time();terms=readatlas()
    assert len(terms)==154782
    reference=originals()
    print('reference',len(reference),time.time()-start,flush=True)
    results=[]
    for k in family:
        a=params(k)
        F,res=integrand(k,terms,mass10,a,at_b=B)
        refcolors={c for j,c in reference if k==j}
        assert set(res)<=refcolors
        _,series=integrand(k,terms,mass10,a)
        for col in sorted(refcolors):
            val=res.get(col,Q(0))
            pol=reference[k,col]
            if k in paired:
                direct=sum(w*Q(1,(i+2)*(i+3))for i,w in enumerate(pol.coeffs()))
                direct*=Q(B*factorial(2*B),factorial(B)**2)
            else:
                assert pol.degree()<=0
                direct=pol[0]
            assert direct==val*F**B,(k,col,direct,val*F**B)
            results.append(dict(k=k,color=col,F=str(F),polynomial_dimension_test=str(direct),
                                reduced_series=list(map(str,series.get(col,Poly([])).coeffs()))))
        print(k,len(res),time.time()-start,flush=True)
    k=(2,2)
    a=params(k)
    F,res=integrand(k,terms,mass10,a)
    expanded=defaultdict(Poly)
    for (c,m,t,p),v in factor22(readcube(k)).items():
        expanded[labels[c]]+=v*prod(y**j for y,j in zip(mass10,p))*prod(x**i for x,i in zip(a,t))/F
    assert res==expanded,(res,expanded)
    report=dict(source_rows=722,diagnostic_dimension=D,points=samples,all_zero_residual=True,
                agreement_with_explicit_triangle_series=True,polynomial_blocks=len(results),data=results)
    (root/'results/v20vvbulk_atlas_test.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
