"""Complete pinches after partial fractioning the double-pole rows."""
from v20jetdbl_cut import read,group,split,Q,colors,results
from v20jetdbl_exact import assemble,compute,layers,projected,MZV
import json,sys
import sympy as sy

def dump(tag,data):
    (results/('v20jetdbl_'+tag+'.json')).write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')

def one(L):
    from v20treecalc import evaltree
    from v20star import Star
    V=[]
    for key,P in sorted(L.items()):
        if key[0]==(11,15) and key[1]==(2,3):continue
        for col in range(3):
            data=[(i,X,D,Q(a,d),0)for c,i,X,D,a,d in P if c==col]
            if not data:continue
            print('start',key,col,len(data),flush=True)
            t=evaltree(key,col,data=data,kind=Star)
            t['color']=colors[col];V.append(t)
            print('done',key,col,list(t['b'])[:3],flush=True)
    return V

def ind(L):
    from v20jetind_reduce import reduce_all,angular
    from v20jetind_exact import periods,N,O,transport,decode,mul,gamma_ratio
    from collections import defaultdict
    X=angular(L)
    if list(L)==[(6,)]:
        # Here all legs have D=(0,-1,-1,0,0); the R+Y letter supplies J.
        assert all(tuple(w[3])==(0,-1,-1,0,0) for w in L[(6,)])
        X={(o,V,i,tuple(x-int(j==4) for j,x in enumerate(K))):v for (o,V,i,K),v in X.items()}
    A=reduce_all(X,verbose=True)
    raw=[(o,J,c,k,list(map(str,v.coeffs())))for (o,J,c,k),v in sorted(A.items())]
    G=periods(N)
    total=defaultdict(lambda:[O]*(N+1))
    for opp in [True,False]:
        R=transport(opp,G,raw)
        d=len(R[0][0])
        for side,J,c,i,poly in raw:
            if side!=opp:continue
            r,z=divmod(i,d)
            for j,v in enumerate(poly):
                if Q(v):
                    for k in range(N+1-j):
                        total[tuple(J),c][j+k]+=R[r][k][z]*Q(v)
    pref=mul(gamma_ratio((-1,-1),(1,)),[8*(-1)**k for k in range(N+1)])
    return [dict(J=J,color=colors[c],b={str(i-5):str(x)for i,x in enumerate(mul([decode(v)for v in row],pref))if x})for (J,c),row in sorted(total.items())]

def dbl(L):
    Z=MZV(7)
    st=layers(Z,(1,0,3,2))
    V=[]
    for col in range(3):
        T,cnt=projected(L,col)
        vals={K:compute(T,K,st,Z)for K in sorted({k for k,d,i in T})}
        f=assemble(T,cnt,vals,'E or F pinched')
        V.append(dict(color=colors[col],b=dict(zip(map(str,f['powers']),f['values']))))
    return V

if __name__=='__main__':
    U=group(split(read())[0])
    for mode in sys.argv[1:]:
        if mode=='cross':
            from v20jetdbl_cross import residues
            W=group(residues())
            for k,func in [('one',one),('ind',ind)]:dump('cross_'+k,func(W[k]))
        else:
            if mode not in ('one','ind','dbl'):raise ValueError(mode)
            dump('pinch_'+mode,globals()[mode](U[mode]))
