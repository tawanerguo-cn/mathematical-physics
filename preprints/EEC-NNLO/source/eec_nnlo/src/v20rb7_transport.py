"""Analytic boundary and Fuchs companion for the single-pole case."""
from v20rb7_lower import *
from v20rv_fuchs import gauss

def branch_value(h,seed,N):
    p,v,u,d=seed
    A=h+u;D=h+d;P=2*h+1+p;nu=4*h+v
    lo=1/B(h,h)
    g=lo*B(A,nu+1)*B(1-A,P+A)
    F=gauss(P,1-A,1+P)
    # Compute the unit 3F2 through two meromorphic half-beta integrals.
    val=F.beta(C(1),A+nu+1,N)
    reg=lo*B(A-1,D-1)/((nu+1)*(nu+2))
    return Mat([[reg],[reg*(A-1)/(A+D-2)]]),Mat([[g*val],[0]])

def transport(h,N,low,seed):
    U,V,M=upper_data(h,seed,low)
    H,D,E=gauge(U,V,low.F,M)
    n=low.dim
    A=blocks(low.F.A,Mat(n,2),D,U)
    B1=blocks(low.F.B,Mat(n,2),E,V)
    G=sum(H.values(),Mat(2,n))
    assert seed[2]-1==low.lo[2] and seed[3]>seed[2]
    T=Mat(n+2,1)
    J=eye(n+2)
    for (e,X),Y in zip(low.seeds,branch_value(h.mid(),seed,N)):
        v=stack(X,Y-G*X)
        err=A*v-v*e
        assert max(abs(z)for row in err.tolist()for z in row)<R('1e-30')
        term=v*half**e
        T+=term
        for m in range(1,N):
            term=(((m+e)*J-A).solve(((m-1+e)*J-A-B1)*term)/2).mid()
            T+=term
    assert max(abs(T[j,0]-low.F.v[j,0])/(1+abs(T[j,0]))for j in range(n))<R('1e-13')
    return Sys(A,B1,T),H

def projected(h,tab,N,debug=False):
    start=time.monotonic()
    keys,res,pol=descend(h,tab)
    seed=canonical(h,pol,res)
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    if debug:print('reduce',seed,len(res),len(specs),time.monotonic()-start,flush=True)
    low=Lower(h,N,specs)
    F,H=transport(h,N,low,seed)
    if debug:print('connection',low.lo,low.j0,low.levels,time.monotonic()-start,flush=True)
    n=low.dim
    d=n+2
    rows=defaultdict(list)
    offset=min(k[1]for k in res)
    l0=min(k[2]for k in res)
    for (t,k,l,a,s),v in res.items():
        rows[t].append((k-offset,l-l0,a,s,v))
    W=defaultdict(lambda:Mat(len(keys),d))
    Z=Mat(1,2)
    for t,data in rows.items():
        if t[0]=='T':
            r=t[1]
            cols=[join(Mat(1,n),Mat([[1-r,r]]))]
            cols.extend(join(Mat([H[j].tolist()[r]]),Z)for j in range(1,max(H)+1))
        else:
            D=low.coefficient(t)
            cols=[join(D.get(j,Mat(1,n)),Z)for j in range(max(D)+1)]
        # C(x) is row vector sum_l L^l cols[l]. Generate x^k C(x)
        # incrementally and combine the external powers before integration.
        tmp=defaultdict(lambda:defaultdict(list))
        for k,l,a,s,w in data:tmp[k][a,s].append((l,w))
        for k in range(max(tmp)+1):
            if k:
                cols=[cols[0]]+[cols[j]-cols[j-1]for j in range(1,len(cols))]+[-cols[-1]]
            for (a,s),weights in tmp[k].items():
                for l,w in weights:
                    for j,r in enumerate(cols):
                        W[l+j,a,s]+=w*r
    if debug:print('weights',len(W),time.monotonic()-start,flush=True)
    low.clear()
    G={}
    for (j,a,s),Y in W.items():
        G[j+l0,0,a,s,0]={(keys[r],i):w for r,row in enumerate(Y.tolist())for i,w in enumerate(row)if w}
    return F.wt(0,2*h+1),G,offset

def single(h,tab,N,angles=('0.5',),shift='1e-18',reg='1e-20',debug=False):
    F,G,offset=projected(h,tab,N,debug)
    return outer_fast(F,G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    import sys
    from v20master_rr import collect,evaluate
    ctx.prec=620
    start=time.monotonic()
    h=C('1.043')
    T=inputs(tuple(map(int,sys.argv[1:]))or(357,))
    tab=compile2(T)
    ans=single(h,tab,202,('0.5','M1'),'1e-13','1e-14',True)
    ref=evaluate(collect(T),h-1,146)
    print('total',time.monotonic()-start,flush=True)
    for k,v in ans.items():print(k,v['0.5'].str(14),(v['M1']/ref[k][1]-1).str(10))
