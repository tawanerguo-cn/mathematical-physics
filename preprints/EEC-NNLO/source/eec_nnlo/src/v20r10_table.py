"""Fold all coefficients of a requested detector order onto the weight-three table.
Positive powers are reduced by polynomial division before separating poles."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_weight3 import *
from v20rvjet_bfast import grouped

from v20rvjet_apush import parts
from v20rvjet_bfast import divide
def rows(order):
    from v20r10_poles import dest,blocks

    groups=defaultdict(dict)
    for a,z in blocks():
        for c,n,m,j,t,y in read(dest(a,z,order)):
            x,v,r,A,C,g=t
            v0=Series([Q(t)for t in y],prec=cap)
            p=(v+r+g+1,x,v,r,C,A)
            key=p,j%2,(c,n)
            T=groups[m,int(j==2)]
            if key in T:T[key]+=v0
            else:T[key]=v0
    return groups
def destrows(order,name):
    return results/f'v20r10_poles_v2_{order}'/f'ibp_{name}.json.gz'
def table(order):
    local();ti=time.perf_counter()
    K=read(results/'v20r10_weight3.json')['kernels']
    T=defaultdict(lambda:defaultdict(Q))
    work=rows(order)
    while work:
        m,l=min(work,key=lambda t:len(work[t]))
        V=work.pop((m,l))
        name=f'{m}_{l}'
        path=destrows(order,name)
        if not path.exists():
            E=S.Euler(m,l==1)
            A={}
            # Bound peak storage while keeping the mass and weight kernels shared.
            if len(V)>15000:
                for c0 in sorted({k[-1][0]for k in V}):
                    group={k:V[k]for k in V if k[-1][0]==c0}
                    A.update(grouped(1,E,group,verbose=False))
                    divide.cache_clear();parts.cache_clear()
                    del group
            else:A=grouped(1,E,V,verbose=False)
            D=grouped(2,E,A,verbose=False)
            tmp=[[i,c,n,list(map(str,u.coeffs()[:cap]))]for (p,i,(c,n)),u in D.items()if u.length()]
            write(path,tmp)
            E.coeff.cache_clear()
            divide.cache_clear();parts.cache_clear()
        D={((),i,(c,n)):Series([Q(x)for x in w],prec=cap)for i,c,n,w in read(path)}
        for key,X in rational_apply(K[name],D).items():
            for s,v in X.items():T[key][s]+=v
        print(name,len(V),len(D),int(usage()[1]),round(time.perf_counter()-ti,2),flush=True)
    V=final(T)
    archive=results/f'v20r10_n{order}_poles.json'
    if order in (-1,0):
        ref={(c,n,j):sy.sympify(q)for c,n,_,j,q in read(results/'v20r10_sum.json')['terms']if n==order and j<=-2}
        assert V==ref,[(key,V.get(key),ref.get(key))for key in sorted(V.keys()|ref.keys())if V.get(key)!=ref.get(key)]
    if archive.exists():
        ref={(c,n,j):sy.sympify(q)for c,n,_,j,q in read(archive)['terms']}
        assert V==ref,[(key,V.get(key),ref.get(key))for key in sorted(V.keys()|ref.keys())if V.get(key)!=ref.get(key)]
    terms=[[c,n,0,j,str(v)]for (c,n,j),v in sorted(V.items())if v]
    write(archive,dict(lanes=425,n=order,through_b=-2,terms=terms,table='v20r10_weight3.json',
        rational=[[c,n,t,[[j,str(q)]for j,q in sorted(Z.items())if q]]for (c,n,t),Z in sorted(T.items())if any(Z.values())]))
    print(terms,flush=True)
if __name__=='__main__':table(int(sys.argv[1]))



