"""A 5 by 5 Cauchy connection allowing the additional x1+x2 in the Gram reduction."""
from v20jetdbl_stage import *
from v20jetdbl import cap,zero as empty,mass,J,one,mix
from v20jetdbl_cross import residues,group
from v20jetdbl_lower import dump
from v20jetdbl_fast import fast
from v20rayform import Set,coefficients

def shifted(pole,i,j):
    # (component, Q,1+Q,m,1/(m-1),1/(m+Q))
    # p^i dp p^(4b) (1+p)^(-8b-j) / (p+m) times the optional angular pole.
    out=defaultdict(empty)
    def base(i,j):
        return J(i+1,j) if pole else {(0,0,0):mass(i+1,j)}
    # Repeated polynomial division by p+m
    for a in range(i):
        for (l,u,v),w in base(i-a-1,j).items():
            out[l,u,v,a,0,0]+=w*(-1)**a
    for a in range(j):
        for (l,u,v),w in base(0,j-a).items():
            out[l,u,v,i,a+1,0]+=w*(-1)**(i+a)
    out[3+pole,0,0,i,j,pole]+=one*(-1)**(i+j)
    return {k:v for k,v in out.items()if v.coeffs()}

def pieces(tag):
    # J=6, either flip 0<->1 (tag=5), or 2<->3 (tag=10).
    data=[]
    for c,i,X,D,n,d in group(residues())['dbl'][2,(6,)]:
        if tag==5 and D[2]>=0:
            a,b,r,s=X;u,v,w,f,l=D
            data.append([c,i,(b,a,r,s),(w,f,u,v,l),n,d])
        if tag==10 and D[2]==-1:
            a,b,r,s=X;u,v,w,f,l=D
            data.append([c,i,(a,b,s,r),(v,u,f,w,l),n,d])
    M,_=mix({(2,()):data},(0,))
    W=defaultdict(empty)
    for (key,E,A,B,pole),c in M.items():
        r,s,a,d,u,v,m,n,q=E
        for (l,Qx,Q1,t,k,y),weight in shifted(pole,A-1,B-1).items():
            if tag==5:
                # m=R/(1+R), m-1=-1/(1+R)
                iR,iS,iA,iD,sign=t,0,-t+k+y-1,0,(-1)**k
            else:
                # m=(1+S)/S, m-1=1/S
                iR,iS,iA,iD,sign=0,-t+k+y-1,0,t,1
            P=(r+iR,s+iS,a+iA,d+1-m-n+iD,u,v-m-n,m,n,q+Qx,Q1,-5,-1,-y)
            W[l,P]+=c*weight*sign
    return {k:v for k,v in W.items()if v.coeffs()}

def extended(Z,tag):
    Fs=factors();R,S=Fs[:2];q=Fs[8]
    num,den=(R,1+R)if tag==5 else(1+S,S)
    G=q*den+num
    D0,C0=start(Z)
    D={f:join(*([Mat([[*M.tolist()[j],0,0]])for j in range(3)]+[zero(2,5)]))for f,M in D0.items()}
    # Reinsert the scalar powers on the new rows.
    extra=Mat([[int(i==j and i>=3)for j in range(5)]for i in range(5)])
    for t,d in zip(Fs,(1,2,0,-2,0,-2,1,1,1,0,-8,0)):add(D,t,extra*d)
    def aux(m,n):return join(zero(3,5),Mat([m,n]))
    null=[0]*5
    A=aux([-4,0,0,4,0],[-1,0,-3,1,3])
    B=aux([4,0,0,-8,0],[1,3,3,0,-8])
    E=aux(null,[0,0,0,0,2])
    U=aux(null,[1,0,3,-1,-1])
    V=aux(null,[-1,-3,-3,0,0])
    add(D,q,U);add(D,1+q,V);add(D,num,A);add(D,den,-A-B-E);add(D,G,E)
    f=gamma_ratio((4,-4),())
    e=[Q(0)]*Z.r
    for w in f:
        for t in sy.Add.make_args(sy.expand(w)):
            if t:
                c,g=t.as_coeff_Mul()
                e[Z.basis.index(g)]+=Q(str(c))/4
    L=Mat([e]);B0=rows(C0,[0]);J0=rows(C0,[1])
    if tag==5:L=B0-L
    C=join(C0,L,J0-L)
    return D,C,(*Fs,G)

def compute_tag(tag,order,show=False):
    Z=MZV(7)
    D,C,Fs=extended(Z,tag)
    assert order[0]==1
    K=Set(D);ix=[K.lookup[fkey(a)]for a in Fs]
    tab={}
    for (l,P),v in pieces(tag).items():
        h=[0]*K.n
        for i,w in zip(ix,P):h[i]+=w
        key=tuple(h)
        if key not in tab:tab[key]=Mat(cap,5)
        for i,z in enumerate(v.coeffs()):tab[key][i,l]+=z
    print('start',tag,order,len(tab),flush=True)
    for j,t in enumerate(order):
        L=Stage(D,order[j:])
        print('step',t,L.n,L.s,L.flags,flush=True)
        D,C=L.advance(C,Z)
        print('rank',C.nrows(),flush=True)
        tab=fast(tab,L,show)
        print('after',len(tab),flush=True)
    assert list(tab)==[()]
    V=coefficients(tab[()],C,Z,7)
    from v20jetdbl_run import multiply
    norm=multiply(gamma_ratio((-1,),(1,1)),[8*(-1)**i for i in range(8)])
    W=multiply(V,norm)
    print(tag,W,flush=True)
    return dict(J=tag,b={str(i-6):str(x)for i,x in enumerate(W)if x})

if __name__=='__main__':
    import sys
    for tag in map(int,sys.argv[1:]):
        V=compute_tag(tag,(1,0,3,2),True);dump('cross_'+str(tag),V)
