"""Scalar U^-1 with I=7,13,15. The extra Sigma is absorbed in the projective weight."""
from v20last import *
from v20rayaudit import audit
def forms():
    x,y,r,s,u,v,t,a,*_=ring().gens()
    A=1+a
    p=x+y+r;G=x+r;P=A*p+s;S=p+s
    D=A*(x+y)+s;X=A*x+s;B=x+s;L=G+s;K=A*G+s
    return x,y,r,s,a,A,G,P,S,D,X,B,L,K
def build(mode,j7=False,precision=6):
    x,y,r,s,a,A,G,P,S,D,X,B,L,K=forms()
    z=Rat([0,1])
    I=eye(1 if mode=='base' else 3)
    Dct={}
    def log(ls,M):
        for f,n in ls:add(Dct,f,M,n)
    log([(x,1),(y,4),(r,1),(s,1),(S,-8),(K,4),(P,-2),(X,-2),(B,2),(L,-1)],I)
    for f in [a,A]:add(Dct,f,zero(I.nrows()))
    W=[(x,3),(y,1),(s,-1),(S,-4),(K,-2),(B,-1)]
    if j7:
        W+=[(x,-1),(s,3),(S,-1),(x+y+r,-1)]
        add(Dct,x+y+r,zero(I.nrows()))
    c=[(r,1),(y,1),(A,2),(P,-1),(X,-1)]
    q=[(y,1),(s,1),(K,1),(x,-1),(P,-1),(X,-1)]
    V=[]
    if mode=='base':
        V=[([],0,Rat([Q(1,2)])),(c,0,z/(1+2*z))]
    else:
        N=zero(3);N[1,0]=1
        M=zero(3);M[2,1]=-1
        times=3 if mode=='C'else 1
        V=[([],2,Rat([times])),(c,0,z*z*times)]
        if mode=='C':
            log([(K,1),(D,1),(P,-1),(X,-1)],N)
            log(c,M)
            V.extend([([],1,-3*z),(c,1,-3*z)])
        elif mode=='left':
            log([(B,1),(K,1),(X,-1),(L,-1)],N)
            log([(a,1),(r,1),(s,1),(X,-1),(L,-1)],M)
            V.append((c+[(B,1),(K,1),(a,-1),(r,-1),(s,-1)],1,-z))
            V.extend([(q,0,z*z),(q+[(X,1),(r,1),(G,-1),(s,-1)],0,-z*z),
                 (q+[(X,1),(B,1),(K,1),(a,-1),(G,-1),(s,-2)],1,z)])
        elif mode=='right':
            log([(B,1),(X,-1)],N)
            log([(a,1),(x,1),(X,-1)],M)
            V.append((c+[(B,1),(a,-1),(x,-1)],1,z))
            V.extend([(q+[(X,1),(x,1),(G,-1),(K,-1)],0,-z*z),
                 (q+[(X,1),(B,1),(a,-1),(G,-1),(K,-1)],1,-z)])
        else:raise ValueError(mode)
    for L,i,z in V:log(L,zero(I.nrows()))
    B=Set(Dct);tab={}
    for L,i,q in V:
        w,k=B.product(W+L)
        if k not in tab:tab[k]=zero(precision+1,I.nrows())
        for j in range(precision+1):tab[k][j,i]+=w*q[j]
    return Dct,tab

def integral(mode,order=None,show=False,j7=False,precision=6):
    ctx.cap=14
    D,A=build(mode,j7,precision)
    if j7 and order is None and mode=='C':order=(7,3,0,1)
    if order is None:order=(1,7,3,2)if mode=='C'else (1,2,0,7)
    Z=mzv(precision)
    V=Z.base if mode=='base'else join(Z.base,zero(2,Z.r))
    if mode=='C'and order[:3]==(7,3,0):
        # c~yr/[x(y+r)] -> infinity. Li2(-c)=-log(c)^2/2-pi^2/6+o(1).
        V[2,1]=Q(-1,6)
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,L.s,L.flags,len(A),flush=True)
        if i==3 and any(t!=1 for group in L.flags for k,t in group):
            from v20jetdbl_general_prepare import terminal
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            if show:print('last',h.nrows(),h.ncols(),flush=True)
            from v20jetdbl_general import close as resolved
            return resolved(L,V,Z,h,show=show)
        D,V=L.advance(V,Z,drop)
        A=forward(A,L,show)
    R=sum(A.values(),zero(precision+1,V.nrows()))
    return coefficients(R,V,Z,precision)
def terms():
    return {m:integral(m)for m in ['base','left','right','C']}

def answer(rows=None):
    from v20edgeB import value
    if rows is None:rows=terms()
    P=sy.pi
    B=value()
    raw=addv0(list(rows.values())+[[0]*6+[B]])
    assert not any(raw[:3])
    # exp(-3 gamma_E b) Gamma(2-2b) / ((1+b) Gamma(1+b))
    f=[8,-24,24+2*P**2,-24-6*P**2+24*sy.zeta(3)]
    q={i-3:sy.expand(sum(raw[i+3-j]*f[j] for j in range(i+1)))for i in range(4)}
    return dict(scope='I=(7,13,15); J=empty; X=(1,1,0,-2), D=(0,-1,0,0,0), original fractions sum to 1.',
                boundary=str(B),sectors={k:list(map(str,v))for k,v in rows.items()},
                b={str(k):str(v) for k,v in q.items()},decimal={str(k):str(sy.N(v,45))for k,v in q.items()})
def addv0(V):
    return [sy.expand(sum(t))for t in zip(*V)]
def save():
    q=answer()
    print(q['b'],q['decimal'],flush=True)
    (results/'v20edgemaster.json').write_text(json.dumps(q,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':save()
