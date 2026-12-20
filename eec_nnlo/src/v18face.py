"""Exact-order Taylor projector on any live face in physical RR coordinates.
Reference evaluation in extended precision. Ordinary angular weights as v18physical.
"""
from v18physical import *
T=np.longdouble
def leading_partition(D,deg,n):
    def weight(L):
        w=1.
        for pair,inside in indices(L):
            k=min(deg[j]for j in inside)
            if any(deg[j]!=k for j in pair):return 0.
            size=sum(D[i]**8 for i in inside if deg[i]==k)**T('.125')
            for j in pair:
                w*=smooth((32*D[j]/size-1)*22/10)
                if not w:return 0.
        return w
    w=[weight(L) for L in trees]
    assert sum(w)>0
    return w[n]/sum(w)
def expand(L,t,V,cosines):
    # polynomial in tau, axes on the face equal tau^2
    deg={31:0};r={31:T(1)}
    Y=np.zeros((5,3,1+sum(V)),dtype=T)
    signs=np.ones(5);vec=dirs(cosines).astype(T)
    for m,i,j in nodes(L)[::-1]:
        if m==31:
            for l in range(5):
                if j>>l&1:signs[l]=-1
            continue
        parent=min((u for u in r if u&m==m),key=int.bit_count)
        a=L.index(m);r[m]=r[parent]*t[3+a];deg[m]=deg[parent]+V[3+a]
        for l in range(5):
            if j>>l&1:Y[l,:,deg[m]]+=np.sqrt(r[m])*vec[a]
    dot=lambda a,b:sum(np.convolve(u,v)for u,v in zip(a,b))
    d=[dot(y,y) for y in Y]
    for p in d:p[0]+=1
    u=[0,0,*V[:3]];a=[1,1,*t[:3]]
    D=[];powers=[];s=[];ex=[]
    for i,j in edges:
        k=min((m for m in deg if m>>i&m>>j&1),key=int.bit_count);l=2*deg[k]
        Z=Y[i]-signs[i]*signs[j]*Y[j];p=dot(Z,Z)
        q=np.convolve(d[i],d[j])
        if signs[i]!=signs[j]:p=np.polynomial.polynomial.polysub(q,p)
        assert np.all(p[:l]==0)
        D.append(p[l]/q[0]);powers.append(l)
        s.append((p[l:]*a[i]*a[j],q));ex.append(l+2*(u[i]+u[j]))
    return np.array(D),powers,np.array(ex),s,prod(r.values())/prod(v[0]for v in d)**2*prod(a)**2
@lru_cache(16)
def lookup(ex0,order):
    ex=np.array(ex0)
    P,M,E,G,A,B,H,K,cols=compile_trace()
    # mask units; 31 and all unused entries are constant padding
    d=np.array([min(ex[row>0],default=0) for row in M]);d[31]=0
    v=d[E].sum(-1);u=np.column_stack([d[P],np.zeros(len(P),int)])[:,G].sum(-1)
    need=v[:,B]-u[:,H]-order
    return d,[(i,j,B[j],H[j])for ell in range(need.max()+1)for i,j in [np.where(need==ell)]]
def project(ex,s,order,h):
    P,M,E,G,A,B,H,K,cols=compile_trace()
    d,terms=lookup(tuple(ex),order)
    L=len(terms)-1
    if L<0:return {} if h is None else {c:0 for c,k in cols}
    y=np.zeros((L+1,32),dtype=T)
    for j,(p,q)in enumerate(s):
        g=[]
        for i in range(L+1):
            g.append(((p[i] if i<len(p)else 0)-sum(w*q[k+1]for k,w in enumerate(g[::-1]) if k+1<len(q)))/q[0])
        for m in np.flatnonzero(M[:,j]):
            if m==31:continue
            k=ex[j]-d[m]
            if k<=L:y[k:,m]+=g[:L+1-k]
    y[0,31]=1
    def mul(f,z):
        return np.stack([sum(f[j]*z[i-j]for j in range(i+1))for i in range(L+1)])
    Z=y[:,E[:,:,0]]
    for i in range(1,E.shape[-1]):Z=mul(Z,y[:,E[:,:,i]])
    inv=[1/Z[0]]
    for i in range(1,L+1):inv.append(-inv[0]*sum(Z[j]*inv[i-j]for j in range(1,i+1)))
    X=y[:,np.column_stack([P,np.full(len(P),31)])]
    U=X[:,:,G[:,0]]
    for i in range(1,G.shape[-1]):U=mul(U,X[:,:,G[:,i]])
    acc=np.zeros(len(A),dtype=T)
    for ell,(i,j,e,g) in enumerate(terms):
        val=sum(inv[k][i,e]*U[ell-k,i,g]for k in range(ell+1))
        np.add.at(acc,j,val)
    if h is None:return {(c,k):(K*acc)[A==i].sum()/120 for i,(c,k)in enumerate(cols)}
    ans=Counter()
    for i,(c,k)in enumerate(cols):ans[c]+=(1-h)**k*(K*acc)[A==i].sum()/120
    return dict(ans)
def face(sec,axes,logs,cosines,h,test=lambda z:6*z*(1-z)):
    n,i,orbit,V,lab=sec
    b=np.array([int(j in axes)for j in range(6)])
    shift=b@V
    A=b@np.array([load_rate[j] for j in lab])
    assert set(lab[j]for j in axes)<={0,1,3,4,7}
    q=np.exp((1-b)*np.array(logs,dtype=T)@V)
    bound=np.array([11]*3+[32768]*3)
    t=q*bound/(bound+1-bound*q*(shift==0))
    D,powers,ex,s,J=expand(trees[n],t,shift,cosines)
    w=leading_partition(D,powers,n)
    if not w:return {}
    v=np.array([u[0]/r[0] if not d else 0 for (u,r),d in zip(s,ex)])
    S=sum(v);v/=S
    anchor=[smooth(110*y-10)for y in v]
    if not anchor[0]:return {}
    w*=anchor[0]/sum(anchor)
    x=np.zeros(5,dtype=T)
    for (l,j),y in zip(edges,v):x[l]+=y;x[j]+=y
    if not callable(test):
        from v18flow import transform
        assert h is None
        power=np.log(J/S**5)-sum(v*load_rate[j]*(1-r)for v,j,r in zip(logs,lab,b))
        w*=10*orbit*abs(round(np.linalg.det(V)))*prod(1+t*(shift==0))*J/S**3
        return [(w*u,power+v,project(ex,a,2*A,None))for u,v,a in transform(ex,s,2*A,test)]
    W=sum(x[l]*x[j]/2*test(y/x[l]/x[j])for y,(l,j)in zip(v,edges)if x[l]*x[j])
    if not W:return {}
    w*=10*orbit*abs(round(np.linalg.det(V)))*prod(1+t*(shift==0))*W
    if h is None:
        power=np.log(J/S**5)-sum(v*load_rate[j]*(1-r)for v,j,r in zip(logs,lab,b))
        return w*J/S**3,power,project(ex,s,2*A,None)
    w*=(math.gamma(2*h)/math.gamma(h)**2)**3*(J/S**5)**h*S**2
    w/=np.exp((h-1)*sum(v*load_rate[j]*(1-r)for v,j,r in zip(logs,lab,b)))
    return {c:w*p for c,p in project(ex,s,2*A,h).items()}
def run():
    rows=[];seen=set()
    logs=np.array([-.93,-.6,-.77,-.58,-.9,-1.1]);cos=(.32,-.37,.62);h=1.035
    for j,s in enumerate(sectors()):
        live=[k for k,l in enumerate(s[-1])if l in (0,1,3,4,7)]
        for axes in [[],live]+[live[:i]for i in range(1,len(live))]:
            key=len(axes),tuple(sorted(s[-1][k] for k in axes))
            if key in seen:continue
            f=face(s,axes,logs,cos,h)
            if not f or max(map(abs,f.values()))<1e-9:continue
            seen.add(key);row=[]
            for t in ([0]if not axes else [-5,-9,-12]):
                u=logs.copy();u[axes]=t;g=interior(s,u,cos,h)
                row.append(float(max(abs(f[c]-g[c])for c in f)/max(map(abs,f.values()))))
            print(j,axes,key,row,flush=True)
            rows.append(dict(sector=j,axes=axes,value={k:float(v) for k,v in f.items()},err=row))
    (root/'results/v18face.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
