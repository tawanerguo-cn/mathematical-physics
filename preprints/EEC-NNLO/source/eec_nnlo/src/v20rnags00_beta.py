"""Direct positive-coordinate marginal for group 70. Integrates the flat Schwinger
direction and the detector energy sharing, then reduces a five-axis dlog problem."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_fused import *
from v20stage import ring,fkey,Mat,Q
from v20rvjet_rat import put
from v20r00_pack import Pack
triangle=(0,5,15)
@lru_cache(None)
def ints(a,d):
    """b int_lambda^1 f^(a-1+2b) (1-f)^(d-1+2b) df, basis (Phi,Y)."""
    if not a and not d:return {(1,0,0):R(Q(1,2))}
    if a<0:
        row=ints(a+1,d);z=(a+d+4*beta)/(a+2*beta);h=-beta/(a+2*beta)
        q=(0,a,d)
    elif d<0:
        row=ints(a,d+1);z=(a+d+4*beta)/(d+2*beta);h=beta/(d+2*beta)
        q=(0,a,d)
    elif a:
        row=ints(a-1,d);z=(a-1+2*beta)/(a+d-1+4*beta);h=beta/(a+d-1+4*beta)
        q=(0,a-1,d)
    else:
        row=ints(a,d-1);z=(d-1+2*beta)/(a+d-1+4*beta);h=-beta/(a+d-1+4*beta)
        q=(0,a,d-1)
    u={k:v*z for k,v in row.items()};put(u,q,h)
    return {k:v for k,v in u.items()if v}
def projected_rational(rx,ry,m,n,d,cap):
    """m,n,d label alpha_1,alpha_2,alpha_3."""
    row={}
    for j in range(min(m,cap-n)+1):
        # Degree in the flat variable is at most twice the external Taylor
        # order. Truncate the expansion after combining all parent terms.
        weight=sum(Q((-1)**(j+k)*comb(m,j)*comb(d,k),n+j+k+1)
                   for k in range(min(d,cap-n-j)+1))
        for (col,L,D),q in ints(rx-n-j,ry+j+1).items():
            put(row,(col,L+d+n+j+1,D+m-j),q*weight)
    return {k:v for k,v in row.items()if v}
@lru_cache(None)
def projected(a,rx,ry,m,n,d,cap):
    row=projected_rational(rx,ry,m,n,d,cap)
    scale=poch(a,-1)*beta/R(Poly([2,3,1]))
    out=[]
    for (col,L,D),v in row.items():
        if not v:continue
        r=v*scale;assert r.val()>=0
        w=Series(r.u.coeffs(),prec=8)/Series(r.v.coeffs(),prec=8)
        out.append((col,L,D,w))
    return out

def connection(U):
    D={k:Mat([[v[0,0],0],[0,v[0,0]]])for k,v in U.D.items()}
    x=ring().gens()[0]
    D[fkey(x)]+=Mat([[0,0],[2,-2]])
    D[fkey(x+1)]+=Mat([[0,0],[0,4]])
    return D

def packbeta(Y,piv=1,cap=100):
    U=Pack(triangle,(),piv,7)
    D=connection(U)
    W=defaultdict(lambda:defaultdict(Series))
    @lru_cache(100000)
    def key(a,A,B,H,rx,ry,rm,rt,rc,rP,L,J):
        # The marginal used alpha_1+alpha_2+alpha_3=1. Restore the
        # homogeneous power before switching to an arbitrary projective gauge.
        mid=2*a-3-H-A-B
        return U.conv((J,L,rm,rc,rt,rP+rx+ry-L-J,0,0,B,mid,A,H,-a),True)
    for a,(lo,V)in Y.items():
        assert not any(lo[8:])
        P=defaultdict(dict)
        for e,w in V.terms():
            r=tuple(map(int,e))
            if r[-1]<8:P[plus(r[:-1],lo)][r[-1]]=w
        for e,q0 in P.items():
            rx,ry,rm,rt,rc,rP,X,Y0,A,m,n,d,B=e
            assert X==Y0==0
            H=2*a-5-A-m-n-d-B
            w=Series([q0.get(j,Q(0))for j in range(max(q0)+1)],prec=8)
            for i in (0,1):
                for col,L,J,q in projected(a,rx,ry,m,n,d,cap):
                    t=key(a,A,B,H,rx,ry,rm,rt,rc,rP,L,J)
                    m0=W[t]
                    v=w*q
                    if col in m0:m0[col]+=v
                    else:m0[col]=v
                rx,ry,rt,rc,A,m,d,B=ry,rx,rc,rt,B,d,m,A
        report('marginal',a,len(V),len(P),len(W))
        del P
    B={}
    for k,V in W.items():
        for col,z in V.items():
            if not z.length():continue
            if k not in B:B[k]=Mat(8,2)
            for n,v in enumerate(z.coeffs()):B[k][n,col]=v
    report('before compact',len(B))
    return D,B
@lru_cache(None)
def cap_for(c,n):
    from v20kernel import routes
    src=routes('RV')
    masks=[src[g]for g,*_ in groups()[list(groups())[70]]]
    e=max(r[0].count(3)for r in masks if any(t[-1]==c for t in r[-1]))
    return 2*(e+n)

def beta_tag(c,n):
    return f'v20rnags00_70_{c}_{n}_beta{cap_for(c,n)}'

def beta_plan(c,n):
    q,rank,piv,order=best(triangle,())
    # The two measurement fractions enter F0 symmetrically. Leaving Y to the
    # final axis lowers the intermediate ranks of the larger finite terms.
    if n==0 and c in (1,2):
        assert piv==0 and order==(4,0,2,3,1)
        order=(4,1,2,3,0)
    return q,rank,piv,order

def beta_run(c,n,run=True):
    tag=beta_tag(c,n)
    if run and (work/(tag+'.json')).is_file():return
    N,E=list(groups())[70]
    T=cached(N,E,70)
    sub={k:v for k,v in T.items()if k[0]==c and k[1][0]<=n}
    del T
    Y=parent(N,sub,n)
    del sub
    plan=beta_plan(c,n)
    report('plan',plan)
    assert plan and plan[2]<3
    cap=cap_for(c,n)
    report('fibre degree',c,n,cap)
    D,A=packbeta(Y,plan[2],cap)
    from v20jthirteen_fast import compact2
    A=compact2(A,D)
    report('after compact',len(A))
    if not run:return Y,D,A
    del Y
    ans,prof=push(D,A,plan[-1],tag,'strong',extra=1)
    atomic(work/(tag+'.json'),dict(group=70,color=c,n=n,plan=plan,profile=prof,b=ans))
    report('done',tag,ans)
    cacheclear();gc.collect()
def beta_sum(limit=0):
    assert limit in (-1,0)
    g=70;N,E=list(groups())[g];T=cached(N,E,g)
    ids=[k for k,*_ in groups()[N,E]]
    tags=sorted(set((c,n)for c,P,_,_ in T for n in range(P[0],limit+1)))
    profile=[];terms=[]
    plan={}
    for c,n in tags:
        obj=json.loads((work/(beta_tag(c,n)+'.json')).read_text(encoding='utf8'))
        assert (g,c,n)==tuple(obj[k]for k in ('group','color','n'))
        assert obj['plan']==json.loads(json.dumps(beta_plan(c,n)))
        plan[f'{c}_{n}']=obj['plan']
        terms.extend([colors[c],n,0,int(j),v]for j,v in obj['b'].items())
        profile.append([c,n,obj['profile']])
    out=dict(N=N,E=E,ids=ids,limit=limit,plan=plan,terms=sorted(terms),profiles=profile)
    if limit==0:
        lp=results/'v20rmv_00_70_-1.json'
        if lp.exists():
            old=json.loads(lp.read_text(encoding='utf8'))
            assert old['ids']==ids and sorted(old['terms'])==[r for r in out['terms']if r[1]<0]
        other=results/'v20rnags00_nonFAA.json'
        if other.exists():
            src=json.loads(other.read_text(encoding='utf8'))
            assert src['ids']==ids and sorted(src['terms'])==[r for r in out['terms']if r[0]!='FAA']
    atomic(results/f'v20rmv_00_70_{limit}.json',out)
    report('sum',70,terms)
if __name__=='__main__':
    import sys
    for v in sys.argv[1:]:
        if v=='all':
            from v20rnags00 import process
            process(70)
            continue
        if v=='sum':
            beta_sum()
            continue
        c,n,run=map(int,v.split(','))
        if run and (c,n)==(2,0):
            from v20rnags00_high import run_high
            run_high()
        else:beta_run(c,n,run)

