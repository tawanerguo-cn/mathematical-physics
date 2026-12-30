"""One additional regular-singular scalar equation for the paired pole."""
from v20rb7_double import *

def double_forcing(seed):
    p,v,u,d=seed
    return ('F',p,v,d,d,0),('B',p,v,d,d,0,0)

def double_system(h,N,low,seed):
    parent,H=transport(h,N,low,seed)
    n=low.dim
    p,v,u,d=seed
    P=2*h+p;nu=4*h+v
    U=P-nu-2
    V=-P
    S=defaultdict(lambda:Mat(1,n+2))
    for t,c in zip(double_forcing(seed),(2,P)):
        for j,row in low.coefficient(t).items():
            S[j-1]+=join(row,Mat(1,2))*c
    S[-1][0,n+1]-=2*P
    for j,r in H.items():
        S[j-1]-=Mat([r.tolist()[1]+[0,0]])*(2*P)
    A=parent.A+parent.B
    I=eye(n+2)
    D={}
    for j in range(max(S),0,-1):
        D[j]=c=S[j]*(A+(j-U-V)*I).inv()
        S[j-1]+=c*(parent.B+(j-V)*I)
    a=blocks(parent.A,Mat(n+2,1),S[0]+S[-1],Mat([[U]]))
    b=blocks(parent.B,Mat(n+2,1),-S[-1],Mat([[V]]))
    mat={}
    for j in range(1,max(max(D),max(H))+1):
        mat[j]=stack(join(H.get(j,Mat(2,n)),Mat(2,2)),D.get(j,Mat(1,n+2)))
    G=sum(H.values(),Mat(2,n))
    G2=sum(D.values(),Mat(1,n+2))
    c=B(h+d-1,h+d-1)/((nu+1)*(nu+2)*B(h,h))
    init=Mat(n+3,1)
    I=eye(n+3)
    for (e,x),y,z in zip(low.seeds,branch_value(h.mid(),seed,N),(c,C(0))):
        old=stack(x,y-G*x)
        col=stack(old,Mat([[z]])-G2*old)
        assert max(abs(w)for w in (a*col-e*col).entries())<R('1e-28')
        f=col*half**e
        init+=f
        for m in range(1,N):
            f=(((m+e)*I-a).solve(((m+e-1)*I-a-b)*f)/2).mid()
            init+=f
    assert max(abs(init[i,0]-parent.v[i,0])/(1+abs(init[i,0]))for i in range(n+2))<R('1e-12')
    return Sys(a.mid(),b.mid(),init.mid()),mat

def project296(h,tab,N,debug=False):
    t=time.monotonic()
    high=ctx.prec
    ctx.prec=350 if N<190 else (460 if N<228 else 645)
    keys,res,seed=pair_lower(h,tab,debug)
    res=coalesce(compress(h,res),debug)
    if debug:print('reduced',seed,time.monotonic()-t,flush=True)
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}|set(double_forcing(seed))
    ctx.prec=high
    low=Lower(h,N,specs,ap_reduce)
    F,H=double_system(h,N,low,seed)
    if debug:print('connected',low.lo,low.j0,low.levels,time.monotonic()-t,flush=True)
    ctx.prec=350 if N<190 else (460 if N<228 else 645)
    G,offset=pack(low,H,res,keys,debug)
    ctx.prec=high
    if debug:print('weights',offset,len(G),time.monotonic()-t,flush=True)
    low.clear()
    return F.wt(0,2*h+1),G,offset

def collapse(T):
    idx,e,terms=T[0]
    w=defaultdict(dict)
    for c,n,m,a,b in terms:w[colors[c]][n,m]=Q(a,b)
    ref=w['FFF']
    key=next(iter(ref))
    ratios={c:g[key]/ref[key] for c,g in w.items()}
    assert all({m:v*q for m,v in ref.items()}==w[c]for c,q in ratios.items())
    table=compile2([(idx,e,[r for r in terms if colors[r[0]]=='FFF'])])
    return table,ratios

def solve296(h,T,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    tab,ratios=T
    F,G,offset=project296(h,tab,N,debug)
    ans=outer_fast(F,G,offset,h,N,angles,shift,reg)
    return {(296,c):{z:v*q for z,v in ans[296,'FFF'].items()}for c,q in ratios.items()}

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=875
    h=C('1.043').mid()
    T=inputs((296,))
    tab=collapse(T)
    if 'probe' in sys.argv:
        st=time.monotonic()
        print('colors',tab[1],len(tab[0]),flush=True)
        ans=solve296(h,tab,201,('0.5','M1'),'1e-13','1e-14',True)
        print('elapsed',time.monotonic()-st,flush=True)
        ref=evaluate(collect(T),h-1,146)
        for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)
    else:
        build('296',T,tab,solve296,sys.argv[1:],settings=((8,'.0035',233),(10,'.0018',208)),
              check=((188,'1e-11','1e-12'),(223,'1e-15','1e-16')),precision=1015)


