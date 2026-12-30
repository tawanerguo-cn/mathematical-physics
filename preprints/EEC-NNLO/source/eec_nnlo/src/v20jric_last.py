"""Contraction 1 of the remaining FAA source for detector 02."""
from v20jric_rend import *
from v20jpent_last import last
from v20rvjet_ix import ai
from v20rvjet_ibnd import *
from v20rvjet_ix import us
from v20jric_r import RFast
@lru_cache(None)
def vws(j):
    a,c,A,C,r=slope_i(j)
    L,R0,G,H,D,F=ai(j)
    m=L.rows;I=s.eye(m);J=s.eye(2)
    X0=s.Matrix([[0,0],[-4,0]])
    X1=s.Matrix([[0,0],[4,4]])
    Q1,Q4=(X0,X1)if j==1 else (X1,X0)
    AA=kron(I,s.diag(0,-4))
    M=[kron(V,J)for V in (L+I*A,R0+I*C,D,F,0*I)]
    M[1]+=kron(I,Q1);M[4]+=kron(I,Q4)
    n=2*m;d=3*n;W=s.eye(d)
    X=[W[:n,:],W[n:2*n,:],s.zeros(n,d),s.zeros(n,d),W[2*n:,:]]
    T0=-M[0]*X[0]-M[1]*X[1]-M[4]*X[4]
    for i in range(1,m):
        for h in range(2):
            k=2*i+h;X[i+1][k,:]=T0[k,:]/M[i+1][k,k]
    pairs={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),
           (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),
           (0,4):(0,-1,0,0,1,0),(1,4):(1,-1,0,1,0,0),
           (2,4):(0,-1,0,1,0,0),(3,4):(0,-1,0,0,0,1)}
    out=[]
    for k,S in enumerate((2*I,5*I,G+I,H+r*I,-8*I,0*I)):
        def row(i):
            v=(kron(S,J)+pairs[1,4][k]*AA)*X[i]
            for l in range(5):
                if i!=l:v+=M[l]*(X[i]-X[l])*pairs[min(i,l),max(i,l)][k]
            return v
        out.append(s.Matrix.vstack(*(row(i)for i in (0,1,4))))
    return M,X,tuple(out)

@lru_cache(None)
def vlift(j):
    M,X,W=vws(j);d=W[0].rows
    E=[kron(w,s.eye(6))+kron(s.eye(d),g)for w,g in zip(W,eixp()+(s.zeros(6),))]
    d*=6
    U=E[2:]if j==1 else E[2:5]
    assert j==1 or E[5].is_zero_matrix
    roots=len(U)
    F=[s.diag(*(roots*[L])) for L in (E[0]+E[4],E[1],E[5])]
    for i in range(roots):
        for l in range(roots):
            if i==l:continue
            for k,h in enumerate(deltai(1,i,l)[1]):
                if h:
                    F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=h*U[l]
                    F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=h*U[l]
    return M,X,U,F

class VFast(Fast):
    def __init__(self,j):
        self.j=j
        self.U,self.Y,self.Z,self.T=vlift(j)
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]
def source():
    a=defaultdict(R)
    for pw,nu,eta,A,h,v0 in last(1,1):
        p,q,f,x,y,r,v,w,d,g=map(int,pw)
        assert (w,d,g)==(0,0,1) and h in (0,'v','z','r')
        at=(tuple(map(int,nu)),eta,A)
        assert at==((1,0,0),0,2)
        if h:
            if h=='z':
                for i in range(v+1):
                    a[h,2,(p,f,q,y+i,x,r+v-i,0)]+=v0*comb(v,i)
            else:
                a[h,1,(p,q,f,x,y,r,v)]+=v0
        if q<0:
            for i in range(v+1):
                a[0,2,(p,f,q,y+i,x,r+v-i,0)]+=v0*comb(v,i)
        else:a[0,1,(p,q,f,x,y,r,v)]+=v0
    return {k:v for k,v in a.items()if v}

@lru_cache(None)
def zangular(j,f,q):
    if q>=0:return {(u,w,0,i,h,k):v for (u,w,i,h,k),v in angular(j,f,q,1).items()}
    assert j==1 and f>=0
    # z'=1-z, w'=1-w, D'=-E, E'=-D, Y'=-Z.
    return {(u,0,w,h,i,(0,2,1)[k]):v*sign(i+h+int(k!=0))
            for (u,w,i,h,k),v in angular(2,q,f,1).items()}
def weightsV(raw,kind,j):
    n,Gn=norm();h,Gh,L=alpha((1,0,0),0,2,1)
    G=combine(Gn,Gh);D={}
    assert kind in (0,'v','z','r')
    for (tag,J,pw),value in raw.items():
        if j!=J or tag!=kind:continue
        p,q,f,x,y,r,v=pw
        x0=x+int(j!=2);y0=y+int(j!=1);r0=r+1
        power=(q+f+r0-1,p+x0+y0+v-1,-1,r0-1,-r0-x0-y0-v)
        coeff=n*h*value*Q(-1,4)
        for (i,k,l,h0,h1,a),wt in zangular(j,f,q).items():
            for (d,u),w in L.items():
                e=add(power,add(d,(0,0,i,0,0)))+(0,k+x0-1,l+y0-1,h0,h1,v)
                key=(2*a+1)*6+u if tag in ('v','z')else a*6+u
                addterm(D,(e,key,G),cv(w*wt*coeff))
    return D
def vpath(h,j):return results/f'v20jric_last_{h}_{j}.json'
def reduceV(raw,tag,j):
    fn=vpath(tag,j)
    if fn.exists() and (j!=2 or json.loads(fn.read_text(encoding='utf8')).get('exchanged_x')):return
    tau=time.time()
    U=(VFast if tag in ('v','z') else (RFast if tag=='r' else Fast))(j)
    X=first(U,weightsV(raw,tag,j))
    if tag=='r':X={(p,2*k+1,g):v for (p,k,g),v in X.items()}
    Z=grouped(1,U,X);del X
    W=grouped(2,U,Z);del Z;U.clear()
    rows=[[int(k),g,list(map(str,v.coeffs()))]for (p,k,g),v in W.items()if v.length()]
    val=min((next(k for k,q in enumerate(row)if Q(q)) for i,g,row in rows),default=8)
    data=dict(j=j,kind=tag,valuation=val,rows=rows,exchanged_x=(j==2))
    fn.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    print('reduced',tag,j,'val',val,'terms',len(rows),'elapsed',round(time.time()-tau,2),flush=True)
def run():
    raw=source()
    print(Counter((tag,j)for tag,j,pw in raw),flush=True)
    for tag,j in [('z',2),('v',1),(0,2),(0,1),('r',1)]:
        if not any(t==tag and j==h for t,h,p in raw):continue
        reduceV(raw,tag,j)
        gc.collect()
if __name__=='__main__':run()
