"""Unintegrated angular function of the Mellin third pole, chain 013715."""
from v20jric_audit4_sum import *
from v20rvjet_scalar import rows as raw,lower
from flint import fmpz_mat
import sympy as sy
N=(0,1,3,7,15)
D,E,u,v=sy.symbols('D E u v',positive=True)

def selected(color='FFF'):
    a=json.loads((results/'v20rvjet_complete33.json').read_text(encoding='utf8'))
    return tuple(tuple(t[1])for t in a['families']if t[0]==color)
def target(c='FFF',tags=None):
    if tags is None:tags=selected(c)
    packet=defaultdict(Poly)
    for k,e,n,p in raw():
        if k!=c or n!=N or e not in tags:continue
        for idx,j,z in lower(e,n,p):packet[idx]+=Poly([0]*j+[z])
    return [(k,None,p) for k,p in packet.items()if p]
def prepare(T,N=N):
    order=perm[0]
    # At fixed D,E there are m+1 integration coordinates. A b^j
    # numerator after extracting Gamma(1-b)/b needs at least j+2 faces.
    m=sum(i<8 for i in N)
    lo,wl,out=combine(T,N,order,tuple(range(m)),fixed=True)
    P,B,V,M,_,slope=chart(N,order)
    V=V[V[:,2]==0]
    U=np.delete(V,2,axis=1)
    Ctx0=Ctx.get(('x','y')+tuple('a'+str(i)for i in range(U.shape[1]-2))+('z',))
    x,y,*a,z=Ctx0.gens()
    pol=[g.compose(x,y,Ctx0.constant(1),*a,Ctx0.constant(1))for g in P]
    y=Pull(U,pol).matrix()
    M=np.stack([(U@np.array(supp(g)).T).min(1)for g in pol],axis=1)
    slope=V@np.array([2,2,1]+[0]*(V.shape[1]-3))-8*M[:,0]+M[:,5]-2*M[:,6]
    ar=[]
    for g in P:
        e=list(g.terms());A=np.array([list(map(int,h))for h,w in e]);val=A[:,:-1]@V.T
        val-=val.min(0)
        ar.append((A,val,[w for h,w in e]))
    weights=[]
    for b,G in out.items():
        e=list(G.terms());A=np.array([list(map(int,h))for h,w in e]);val=(A[:,:-1]+lo[:-1])@V.T+wl@M.T
        for k,(i,j)in enumerate(pairs):
            H=val+(B[i]+B[j])@V.T
            weights.append((b,k,A,H,[w for h,w in e]))
    print('fixed',len(V),len(y),lo,wl,[(b,len(h))for b,h in out.items()],flush=True)
    return lo,wl,V,U,y,slope,ar,weights
def inspect(T,N=N):
    lo,wl,V,U,y,slope,ar,weights=prepare(T,N)
    stat=Counter();examples={}
    for b,k,A,H,w in weights:
        J=H<=0
        for q in y:
            n=J[:,q].sum(1)+1-b
            for i in np.flatnonzero(n>=3):
                f=q[H[i,q]<=0];z=q[H[i,q]>0]
                key=int(n[i]),b,int(min(H[i,f])),len(z),bool(any(slope[f]==0))
                stat[key]+=1
                examples.setdefault(key,(k,U[f].tolist(),H[i,f].tolist(),slope[f].tolist(),A[i].tolist()))
    print(N,stat,flush=True)
    if any(q[0]>3 or q[2]<0 for q in stat):print(examples,flush=True)
def mon(i=0,j=0):return u**int(i)*v**int(j)
def pieces(T,N=N):
    lo,wl,V,U,y,slope,ar,weights=prepare(T,N)
    for b,k,A,H,w in weights:
        J=H<=0
        for q in y:
            n=J[:,q].sum(1)+1-b
            tmp=defaultdict(list)
            for i in np.flatnonzero(n>=3):
                f=q[H[i,q]<=0]
                assert n[i]==3 and not any(H[i,f]) and all(slope[f]!=0)
                tmp[tuple(map(int,f))].append(i)
            for f,idx in tmp.items():
                f=list(f);z=[j for j in q if j not in f]
                pre=sy.Rational(8*abs(int(fmpz_mat(U[q].tolist()).det())),prod(map(int,slope[f])))
                p=sum(mon(*H[i,z])*D**int(A[i,2]+lo[2]-1)*E**int(A[i,-1]+lo[-1])*sy.Rational(str(w[i])) for i in idx)
                for (G,R,cf),a in zip(ar,wl):
                    if not a:continue
                    g=sum(mon(*R[t,z])*D**int(G[t,2])*E**int(G[t,-1])*sy.Rational(str(cf[t]))for t in np.flatnonzero((R[:,f]==0).all(1)))
                    p*=g**int(a)
                yield k,tuple(sorted(f)),tuple(z),sy.factor(p*pre/mon(*([1]*len(z))))
def view(T):
    for k,f,z,p in pieces(T):
        if p:print(k,f,z,p)
def calc(T,N):
    total=0
    for k,f,z,p in pieces(T,N):
        if not p:continue
        if len(z)==2:
            if sy.degree(sy.denom(p),u)==2:p=p.xreplace({u:v,v:u})
            assert not sy.numer(p).has(v)
            g=sy.factor(sy.denom(p))
            assert sy.degree(g,v)==2 and not sy.discriminant(g,v),g
            p=sy.cancel(sy.numer(p)/sy.powdenest(sy.factor(sy.sqrt(g.subs(v,0)*g.subs(v,1))),force=True))
        else:assert len(z)==1
        y=sy.Symbol('y',positive=True)
        h=sy.Poly(sy.cancel(p.subs(u,y/(1-y))/(1-y)**2),y)
        total+=sum(w/(j+1)/2**(j+1)for (j,),w in h.terms())
    form=sy.expand(sy.cancel(total))
    c=[form.coeff(1/D).subs(E,sy.oo),form.coeff(1/E).subs(D,sy.oo),form.coeff(1/D).coeff(1/E)]
    assert not sy.expand(form-c[0]/D-c[1]/E-c[2]/D/E)
    print(N,c,sum(c),flush=True)
    return c
def compute():
    out={''.join(map(str,n)):calc(t,n)for n,t in rows('FFF').items()}
    out['sum']=list(map(sum,zip(*out.values())))
    out['selected33']=calc(target(),N)
    (results/'v20jric_audit4_bulk.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    print(out['sum'])
if __name__=='__main__':compute()
