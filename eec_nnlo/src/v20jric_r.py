"""Extra top-remainder source, i1, with H=2F1(1,4b;1+4b;r).
Use (1,H-1) with each old component of the eikonal system."""
from v20jric_exact import *
from v20jric_extra import charts
from flint import fmpq_poly as Poly
from v20rvjet_ix import ws,eixp,deltai

@lru_cache(None)
def lifted(j=1):
    U,Y,W=ws(j,True)
    d=W[0].rows
    # H-1 obeys d(H-1)=-4 b (H-1) dlog r - 4 b dlog(1-r).
    dr=(1,0,0,1,-1,0);ds=(0,1,0,0,-1,0)
    E=[]
    for k,(L,g)in enumerate(zip(W,eixp()+(s.zeros(6),))):
        A=kron(L,s.eye(6))+kron(s.eye(d),g)
        B=s.Matrix([[0,0],[-4*ds[k],-4*dr[k]]])
        E.append(kron(A,s.eye(2))+kron(s.eye(6*d),B))
    d*=12
    V=E[2:]if j==1 else E[2:5]
    assert j==1 or E[5].is_zero_matrix
    h=len(V)
    F=[s.diag(*(h*[L]))for L in (E[0]+E[4],E[1],E[5])]
    for i in range(h):
        for l in range(h):
            if i==l:continue
            for k,q in enumerate(deltai(1,i,l)[1]):
                if q:
                    F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=q*V[l]
                    F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=q*V[l]
    return U,Y,V,F
class RFast(Fast):
    def __init__(self,j=1):
        self.j=j
        self.U,self.Y,self.Z,self.T=lifted(j)
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]

def rawsource():
    from v20jpent_rpole import rpole
    out=defaultdict(R)
    for pw,nu,eta,A,H,val in rpole(1):
        for j,t,a,s0 in charts(pw,1):
            p,q,f,x,y,r,v,d,g=a
            x0=x+int(j!=2);y0=y+int(j!=1);r0=r+int(j!=0)
            power=(1+q+f+r0-2*g+t,1+p+x0+y0+v-2*g+d,-g,r0-g,-2-r0-x0-y0-v+2*g-d)
            key=j,power,x0,y0,v,f,q,g,tuple(map(int,nu)),eta,A
            out[key,0]+=val*s0
            if H:out[key,1]+=val*s0
    return {k:v for k,v in out.items()if v}
def weightH(raw,j):
    n,Gn=norm()
    D=[{},{}]
    for ((qj,power,x0,y0,v,f,q,g,nu,eta,A),H),val in raw.items():
        if qj!=j:continue
        h,Rg,L=alpha(nu,eta,A,g)
        coeff=n*h*val*Q(-1,4)**g
        G=combine(Gn,Rg)
        for (i,k,h0,h1,l),a in angular(j,f,q,g).items():
            ww=coeff*a
            for (d,u),w in L.items():
                e=add(power,add(d,(0,0,i,0,0)))+(0,k+x0-g,y0-g,h0,h1,v)
                addterm(D[H],(e,l*6+u,G),cv(w*ww))
    return D
def pathH(j):return results/f'v20jric_rpole_weight{j}.json'
def reduceH(raw,j):
    active=any(k[0]==j and H for k,H in raw)
    tau=time.time();U=(RFast if active else Fast)(j)
    print('connection',j,round(time.time()-tau,2),flush=True)
    S={}
    for H,T in enumerate(weightH(raw,j)):
        if not T:continue
        X=first(U,T)
        for (p,k,g),w in X.items():S[p,2*k+H if active else k,g]=w
    A=grouped(1,U,S);del S
    L=grouped(2,U,A);del A
    U.clear()
    rows=[[int(k),g,list(map(str,v.coeffs()))]for (p,k,g),v in L.items()if v.length()]
    val=min((next(k for k,q in enumerate(row)if Q(q)) for i,g,row in rows),default=8)
    print('r-valuation',j,val,len(rows),round(time.time()-tau,2),flush=True)
    pathH(j).write_text(json.dumps(dict(j=j,active=active,valuation=val,rows=rows),separators=(',',':'))+'\n',encoding='utf8')
def main():
    data=rawsource()
    print('weights',Counter((key[0],H)for (key,H)in data),flush=True)
    for j in sorted(set(k[0]for k,H in data)):
        if not pathH(j).exists():reduceH(data,j)
if __name__=='__main__':main()
