"""Exact y^{5b} RV pole coefficients by integration along positive rays."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5_form import *
from v20raypush import Stage,forward,MZV,vectors,coefficients
from v20rayaudit import audit
import sympy as sp

def regular():
    return reg(tuple(sum(t**j for t in (1,-1,-1,-4,4))-sum(t**j for t in (2,-2,5,-3))for j in range(2,7)))

def solve(ix,other=False,verbose=False,stop=-4,by_family=False):
    (A,outer),rays=groups()[ix]
    d=len(A)+1
    V=[u for u in options(A,outer)if u[0]==0]
    if not V:raise ValueError(ix,A,outer)
    u=V[0]
    if other:u=next((v for v in V if v[-2]!=u[-2]and v[-1]!=u[-1]),V[-1])
    _,_,t,f,order=u
    D,F=geo(A,outer,f)
    T=form(ix,stop,by_family)
    J=table(T,D,F)
    tot=set().union(*(j.keys()for j in J.values()))
    rays2=audit(D,tot,list(order),False)if tot else []
    assert not any(s==0 and m<=0 for v,s,m in rays2)
    lo=min((next(i for i,x in enumerate(w.coeffs())if x)for j in J.values()for w in j.values()),default=d+3+stop)
    N=d+3+stop-lo
    Z=MZV(N);C=Z.base
    tab={k:vectors({a:w.right_shift(lo)for a,w in q.items()},N) for k,q in J.items()}
    rank=[]
    for i,j in enumerate(order):
        layer=Stage(D,order[i:])
        D,C=layer.advance(C,Z)
        rank.append(C.nrows())
        tab={k:forward(T,layer)for k,T in tab.items()if T}
        if verbose:print(i,j,len(D),C.nrows(),N,sum(map(len,tab.values())),int(usage()[1]),flush=True)
    assert not D
    out=[]
    for (c,n),U in tab.items():
        if not U:continue
        assert set(U)=={()}
        V=coefficients(U[()],C,Z,N)
        for j,p in enumerate(V):
            if p:out.append([c if by_family else colors[c],n,j+stop-N,str(sp.expand(p))])
    return dict(i=ix,chain=A,outer=outer,fix=f,order=order,rank=rank,weight=N,
                source=[r for r,_ in rays],rays=len(rays2),input=len(T),terms=sorted(out))

def name(ix,other=False,stop=-4):
    tag='' if stop==-4 else f'_{-stop}'
    return results/'v20backm5'/f"{ix:02}{'b' if other else 'a'}{tag}.json"

def run(idx,other=False,verbose=False,stop=-4):
    ti=time.perf_counter()
    for ix in idx:
        dest=name(ix,other,stop)
        if dest.exists():continue
        data=solve(ix,other,verbose,stop)
        if stop>-4:
            early=[r for r in data['terms']if r[2]<=-4]
            assert early==read(name(ix))['terms']
        write(dest,data)
        print(ix,data['weight'],data['rank'],len(data['terms']),round(time.perf_counter()-ti,1),int(usage()[1]),flush=True)
        if other:assert data['terms']==read(name(ix,False,stop))['terms']

def collect(stop=-4):
    T=defaultdict(int)
    aa=[];done=[];same=[]
    for ix in range(len(groups())):
        if not name(ix,False,stop).exists():continue
        done.append(ix);rec=read(name(ix,False,stop));aa+=rec['source']
        if name(ix,True,stop).exists():
            assert read(name(ix,True,stop))['terms']==rec['terms']
            same.append(ix)
        for c,n,j,v in rec['terms']:T[c,n,j]+=sp.sympify(v)
    G=regular()
    out=defaultdict(int)
    for (c,n,j),v in T.items():
        if v:
            for i in range(1+stop-j):out[c,n,j+i]+=v*G[i]
    def entries(S):return [[*k,str(sp.expand(v))]for k,v in sorted(S.items())if sp.expand(v)]
    Y=defaultdict(int,out)
    for (c,n,j),v in out.items():
        if n==-1:
            Y[c,0,j]+=2*v
            if j<stop:Y[c,0,j+1]+=5*v
    print('groups',len(done),'agreed',len(same),'xi',entries(out),'y',entries(Y),flush=True)
    if len(done)==len(groups()):
        assert sorted(aa)==list(range(len(lanes())))
        tag='' if stop==-4 else f'_{-stop}'
        write(results/f'v20backm5_sum{tag}.json',dict(cut='RV',slope=5,rays=len(aa),groups=done,agreed=same,stop=stop,
              fields=['color','n','b','coefficient'],xi=entries(out),y=entries(Y)))
if __name__=='__main__':
    import os
    stop=int(os.environ.get('V20M5_STOP',-4))
    if sys.argv[1]!='sum':
        idx=range(*map(int,sys.argv[2:]))if len(sys.argv)>2 else range(len(groups()))
        run(idx,sys.argv[1]=='other',sys.argv[1]=='debug',stop)
    collect(stop)
