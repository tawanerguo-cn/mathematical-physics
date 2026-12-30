"""Reduce separated detectors in 00 pentagons by a directional derivative of F0."""
from v20rmv_hard import *
from v20r00_pack import Ctx,sumfast,Pack
from v20r00_chart import canonical
from v20rayform import Mat
from flint import fmpq_series as Series
from functools import lru_cache
Qctx=Ctx.get(tuple('x y m t c P a d u v w h j b'.split()))
G=Qctx.gens();x,y,m,t,h,P,yd,xd,*u,z=G
weight=(1+z)*(2+z)
O=(0,)*13
zero0=Qctx.constant(0)
def mono(t):
    return Qctx.from_dict({tuple(t)+(0,):1})
def normalize(L):
    if not L:return None
    lo=tuple(map(min,zip(*(p for p,v in L))))
    return lo,sumfast(v*mono(tuple(k-q for k,q in zip(p,lo)))if p!=lo else v for p,v in L)
def compress(lo,v):
    a=list(lo)
    for j in [5,6,7,4,2]:
        if not v or not v.degrees()[j]:continue
        dst=list(G)
        dst[j]={5:x+y,6:m+y,7:m+x,4:1-t,2:1-x-y}[j]
        c=v.compose(*dst)
        if len(c)<=len(v)*1.3:v=c
    return tuple(a),v
def parent(N,T,n):
    U=defaultdict(dict);common=Poly([2,3,1])
    for (c,E,V,d),v in T.items():
        if E[0]>n:continue
        if len(N)==4:V=V[:3]+(0,)+V[3:]
        Y=U[E,d]
        for h,w in enumerate(v.coeffs()):
            if w:Y[(0,)*8+V+(h,)]=w
    blocks=defaultdict(list);cache={}
    for (E,d),V in U.items():
        q=Qctx.from_dict(V)
        if E not in cache:
            G0=defaultdict(list)
            for (j,a),w in angular(N,E,n-E[0]).items():
                f,o=divmod(w.u*common,w.v)
                assert not o
                if len(N)==4:a=a[:11]+(0,)+a[11:]
                G0[j].append((a,f))
            cache[E]=[]
            for j,items in G0.items():
                lo=tuple(map(min,zip(*(p[:8]for p,v in items))))+(0,)*5
                g=Qctx.from_dict({tuple(i-k for i,k in zip(p,lo))+(m,):x for p,v in items for m,x in enumerate(v.coeffs())if x})
                cache[E].append((j,lo,g))
        for j,lo,g in cache[E]:blocks[d+j].append((lo,g*q))
    D={}
    for a,Y in blocks.items():
        lo,p=normalize(Y)
        if p:D[a]=compress(lo,p)
    status('parent',N,n,{a:len(v)for a,(lo,v)in D.items()})
    return D
def faces(N):
    j=N.index(15)-1 if N[3]==13 else 2
    assert j in (2,3)and N[1]==1 and N[j]^N[j+1]==2
    return [(0,1,y),(1,-1,y),(j,-1,x),(j+1,1,x)]
def reduce0(N,D,chosen=None):
    """On the simplex d_v F0 = -xy * (t if N[3]==7 else 1)."""
    shift=(-1,-1,0,-int(N[3]==7))+(0,)*9
    rows=defaultdict(list);W=defaultdict(list)
    for a,v in D.items():W[a].append(v)
    while W:
        a=max(W);L=W.pop(a)
        if not L:continue
        lo,U=normalize(L)
        if not U:continue
        q=plus(lo,shift);deriv=zero0
        for i,sgn,w in faces(N):
            if chosen is None or chosen==i:
                face=U.subs({str(u[i]):0})
                if face:rows[i,a-1].append((q,sgn*w*face))
            deriv+=sgn*w*U.derivative(8+i)
        if deriv:W[a-1].append((q,deriv))
    return {k:compress(*normalize(v))for k,v in rows.items()}
def mask(N,i):
    T=N[:i]+N[i+1:]
    return tuple(m^T[0]for m in T)
def packface(N,E,i,D,piv):
    M=mask(N,i)
    K=7
    U=Pack(M,E,piv,K)
    B=defaultdict(lambda:[Q(0)]*(K+1))
    S=U.X.n
    terms=[]
    for (j,a),(lo,V)in D.items():
        if i!=j or not V:continue
        f=poch(a,-1)*b/R(Poly([2,3,1]))
        T=Series(f.u.coeffs(),prec=K+1)/Series(f.v.coeffs(),prec=K+1)
        Y=defaultdict(dict)
        for p,v in V.terms():
            p=tuple(map(int,p));nn=plus(p[:-1],lo)
            nu=nn[8:8+i]+nn[9+i:]
            k=U.conv(nn[:8]+nu+(2*a-4-sum(nu),-a),True)
            if p[-1]<=K:Y[k][p[-1]]=Y[k].get(p[-1],0)+v
        for k,y0 in Y.items():
            H=Series([y0.get(j,0)for j in range(K+1)],prec=K+1)*T
            for j,v in enumerate(H.coeffs()):B[k][j]+=v
    B={k:y for k,y in B.items()if any(y)}
    if not B:return U.D,{}
    e,p=U.build(B)
    for j in U.compact_order:
        if not p.degrees()[j]:continue
        C=list(U.C.gens());C[j]=U.rules[j]
        q=p.compose(*C)
        if len(q)<=len(p)*1.05:p=q
    V=defaultdict(lambda:Mat(K+1,1))
    for h,w in p.terms():V[plus(e,tuple(map(int,h[:-1])))][int(h[-1]),0]=w
    return U.D,dict(V)
def trial(i,col,n):
    N,E=list(groups())[i]
    T=cached(N,E,i)
    sub={k:v for k,v in T.items()if k[0]==col}
    D=parent(N,sub,n);C=reduce0(N,D)
    for j,sg,w in faces(N):
        M=mask(N,j);plan=best(M,E)
        a,b0=packface(N,E,j,C,plan[2]);status('face',i,col,n,j,M,len(b0),plan)
if __name__=='__main__':
    guard(900)
    for a in sys.argv[1:]:trial(*map(int,a.split(',')))

def contracted(i,N,E,T,ans,ids,select=()):
    D=defaultdict(int);plan={};profile=[]
    for j,w,x0 in faces(N):
        plan[j]=best(mask(N,j),E)
        if mask(N,j)==(0,1,5,15) and os.environ.get('RMV_PROJECT','0')=='1':
            plan[j]=(576,(2,3,4,4,3,2),4,(5,1,4,3,2,0))
    for c in sorted(set(k[0]for k in T)):
        sub={k:v for k,v in T.items()if k[0]==c}
        for n in range(min(k[1][0]for k in sub),1):
            C=None
            for j,w,x0 in faces(N):
                if select and j not in select:continue
                f=dest/f'{i}_{c}_{n}_{j}.json'
                if not f.exists():
                    if C is None:C=reduce0(N,parent(N,sub,n))
                    A,B=packface(N,E,j,C,plan[j][2])
                    status('face',i,c,n,j,len(B),plan[j])
                    if B:val,P=push(A,B,plan[j][3])
                    else:val,P={},[]
                    f.write_text(json.dumps([val,P])+'\n',encoding='utf8')
                    cacheclear();gc.collect()
                val,P=json.loads(f.read_text(encoding='utf8'))
                for a,t in val.items():D[c,n,int(a)]+=s.sympify(t)
                profile.append([c,n,j,P]);status('done',i,c,n,j)
    if select:return
    terms=[[colors[c],n,0,j,str(y)]for (c,n,j),q0 in sorted(D.items())if(y:=s.expand(q0))]
    ans.write_text(json.dumps(dict(N=N,E=E,plan=plan,ids=ids,limit=0,terms=terms,profiles=profile),indent=1)+'\n',encoding='utf8')

