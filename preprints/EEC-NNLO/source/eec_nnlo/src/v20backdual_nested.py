"""Third Euler axis for A1_A7_C2 with the unscaled lower endpoint g=0."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_c27 import *
from v20rvjet_astage import parts,summary
import gzip
TAGN='A1_A7_C2'
A=s.Matrix([[0,0],[-1,-2]])
B=s.Matrix([[-1,0],[1,-2]])
I=s.eye(2)
Z=(s.zeros(2),I,A,B)
nil=(0,)*6
def deltaG(i,j):
    if i>j:
        q,z=deltaG(j,i)
        return -q,z
    return {(0,1):(-1,nil),(0,2):(-1,(0,0,-1,0,0,0)),(0,3):(1,(-1,1,-1,0,0,0)),
            (1,2):(-1,(0,0,-1,1,0,0)),(1,3):(1,(-1,0,-1,0,0,1)),(2,3):(1,(-1,0,-1,0,0,0))}[i,j]
def update(x,y,c=1):return tuple(i+c*j for i,j in zip(x,y))
@cache
def partsG(t):
    neg=[i for i,x in enumerate(t)if x<0]
    pos=[i for i,x in enumerate(t)if x>0]
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0]if neg else 0
        assert i or t[0]>=0
        return {(i,t[i],nil):1}
    acc=defaultdict(int)
    def step(s,sign=1,y=nil,f=1):
        for (i,n,p),q in partsG(tuple(s)).items():acc[i,n,update(p,y,f)]+=sign*q
    if len(neg)>=2:
        i,j=neg[:2]
        g,y=deltaG(i,j)
        z=list(t);z[j]+=1;step(z,g,y,-1)
        z[j]-=1;z[i]+=1;step(z,-g,y,-1)
    else:
        j=neg[0]if neg else 0
        i=next(i for i in pos if i!=j)
        g,y=deltaG(j,i)
        z=list(t);z[i]-=1;step(z,g,y)
        z[j]+=1;step(z)
    return {k:q for k,q in acc.items()if q}

def conn(a,c):
    T=[x*s.eye(6)for x in (2,2,1,1,0,0)]
    for i in (1,2,3):
        r=slice(2*i-2,2*i)
        for k in (0,2):T[k][r,r]+=A+B
        for j in (1,2,3):
            m=slice(2*j-2,2*j)
            if i!=j:
                for k,l in enumerate(deltaG(i,j)[1]):
                    if l:
                        T[k][r,r]+=l*Z[j]
                        T[k][r,m]-=l*Z[j]
            for k,l in enumerate(deltaG(i,0)[1]):
                if l:T[k][r,m]+=l*Z[j]
    S=[x*s.eye(6)for x in (a+c,-a-c,c,a,0,0)]
    return T,S

def rawN(h):
    name,f,E,u,v,d=h
    assert not E[2]
    out={};pre={}
    for (col,i,j,x,y),p in d.items():
        m=x+y-2*u-v
        if m not in pre:
            pre[m]=[(a,q,k,shifted(t*poch(f,-2)/b))for (a,q,k),t in K(x+y,u,v).items()]
        t=Series(p.coeffs(),prec=6)
        for a,q,k,r in pre[m]:
            tag=(i+j-E[5]-1+a,-i-j+E[5]+E[6]+v+E[4]+m-1,j-1,i-1,0,-E[4],
                 y-1,u+v-y-1,a,q-m)
            addterm(out,(tag,k,col),t*r)
    return {k:q for k,q in out.items()if q.length()}

def thin(data):
    """Collect t and w polynomials before forming partial fractions of g."""
    by=defaultdict(dict)
    for (p,k,c),v in data.items():
        if v.length():by[p[6:]][p[:6],k,c]=v
    out={}
    for g,block in by.items():
        for (p,k,c),v in compress(block,1).items():
            if v.length():out[p+g,k,c]=v
    return out

def restore(f=-1):
    bank=results.parent/'build/v20backdual'
    with gzip.open(bank/f'thin{f}.gz','rt',encoding='utf8')as g:
        for row in g:
            p,k,col,q=json.loads(row)
            yield tuple(p),k,col,Series(list(map(Q,q)),prec=6)

def collect(raw):
    # Close on one denominator at a time, D=1-t*(1-w*g).
    for i,adj in ((9,(0,8)),(8,(2,6)),(7,(6,)),(3,(2,)),(1,(0,))):
        by=defaultdict(dict)
        for p,x in raw.items():
            if x.length():by[p[i]][p]=x
        while len(by)>1:
            n=max(by)
            d=by.pop(n);dest=by[n-1]
            for p,x in d.items():
                if not x.length():continue
                y=list(p);y[i]-=1
                addterm(dest,tuple(y),x)
                for j in adj:y[j]+=1
                addterm(dest,tuple(y),-x)
        raw={p:x for p,x in next(iter(by.values()),{}).items()if x.length()}
    return raw

def compactN(data):
    by=defaultdict(dict)
    for p,k,col,q in data:by[col,k][p]=q
    out={}
    while by:
        (c,k),raw=by.popitem()
        block=collect(raw)
        print('collect',c,k,len(raw),len(block),usage(),flush=True)
        for p,v in block.items():out[p,k,c]=v
    return out

def principal(raw,c,k):
    # One common denominator. Taylor expansion of its analytic part at each
    # of the three poles avoids expanding all powers of root differences.
    p0=next(iter(raw))
    a,l,h=p0[7:]
    assert max(a,l,h)<=0
    m=(0,-a,-l,-h)
    extra=(h,0,l+h,0,0,0)
    init=(-1)**((a+l)%2)
    def series(i,H):
        x=[{}for _ in range(H)]
        if i:g,y=deltaG(i,0)
        for p,v in raw.items():
            assert p[7:]==(a,l,h)
            j=p[6];u=update(p[:6],extra)
            if i:
                for t in range(min(H,j+1)):
                    idx=update(u,y,j-t),k,c
                    addterm(x[t],idx,v*(init*comb(j,t)*g**(j-t)))
            elif j>=sum(m):addterm(x[H-1-j+sum(m)],(u,k,c),v*init)
        x=[compress(a,1)for a in x]
        for l0 in range(1,4):
            if l0==i or not m[l0]:continue
            ys=[{}for _ in range(H)]
            sg,r=deltaG(i,l0)if i else deltaG(l0,0)
            for j,U in enumerate(x):
                for t in range(H-j):
                    e=-m[l0]-t if i else t
                    coef=comb(m[l0]+t-1,t)*(sg**(e%2))*((-1)**t if i else 1)
                    for (u,k0,c0),v in U.items():
                        if v.length():addterm(ys[j+t],(update(u,r,e),k0,c0),v*coef)
            x=[compress(a,1)for a in ys]
        return x
    for i in range(4):
        H=m[i]if i else max(p[6]for p in raw)+1-sum(m)
        if H<=0:continue
        for j,u in enumerate(series(i,H)):
            if u:yield (i,j-H if i else H-j-1),u

def smart(data):
    by=defaultdict(dict)
    for (p,k,col),v in data.items():by[col,k][p]=v
    work=defaultdict(dict)
    for (col,k),v in by.items():
        for key,u in principal(v,col,k):work[key].update(u)
    return work

class Gstage(BoxEuler):
    def __init__(self):
        self.M=[tuple(map(mat,Z))]
    def integrate(self,data,fast=False):
        # The rationalized D=1-t+t*w*g provides a t*w factor.
        work=smart(data)if fast else defaultdict(dict)
        for index,((p,k,col),x)in enumerate(()if fast else data.items()):
            if index and index%10000==0:print('pf g',index,sum(map(len,work.values())),usage(),flush=True)
            i,j,a,c=p[6:]
            sg=(-1)**((j+a)%2)
            m=update(p[:6],(c,0,a+c,0,0,0))
            for (l,n,r),y in partsG(p[6:]).items():
                addterm(work[l,n],(update(m,r),k,col),x*(sg*y))
        for k in work:work[k]=compress(work[k],1)
        print('partial g',sum(map(len,work.values())),usage(),flush=True)
        out={}
        while work:
            i,n=max(work,key=lambda t:abs(t[1]+1))
            T=work.pop((i,n))
            if n==-1:
                assert i>0
                for (p,k,col),x in T.items():
                    if x.length():addterm(out,(p,k+2*(i-1),col),x)
                continue
            C=self.coeff(0,i,n)
            pair={}
            for (p,k,col),x in T.items():
                if not x.length():continue
                for l,j,u in C[k]:addterm(pair,(p,l,j,col),x*u)
            for (p,l,j,col),x in pair.items():
                if not x.length():continue
                z=[0]*4;z[i]=n+1;z[l]=-1
                for (h,m,r),q in partsG(tuple(z)).items():
                    if h==i and m==n:continue
                    assert abs(m+1)<abs(n+1)
                    addterm(work[h,m],(update(p,r),j,col),x*q)
            if n< -1:
                # Remove the g=0 value of the primitive so it vanishes there.
                # This is b (n+1+bM_i)^-1 sum M_j * (-root_i)^(n+1).
                g,y=deltaG(0,i)
                F=self.M[0][i]
                D=eye(2)/Q(n+1)
                for t in range(1,6):
                    for l in (1,2,3):
                        W=D*self.M[0][l]
                        for (p,k,col),x in T.items():
                            if not x.length()or x.valuation()+t>=6:continue
                            for j in (0,1):
                                if W[k,j]:
                                    z=(update(p,y,n+1),j,col)
                                    addterm(work[l,-1],z,x*Series([0]*t+[W[k,j]*g**((n+1)%2)],prec=6))
                    D=-D*F/Q(n+1)
        self.clear()
        return compress(out,1)

class Nested(Kernel):
    def __init__(self,a,c):
        self.a=a;self.c=c
        F,G=conn(a,c)
        Z0=[lifted(x,y,3)for x,y in zip(F,G)]
        self.M=[None,tuple(map(mat,Z0[2:])),tuple(map(mat,push(Z0)))]
        self.w=ext(F[2:4],G[2:4])
        self.t=ext(push(F),push(G))
        self.C0=inverse5(F[2],G[2])
        self.C1=inverse5(F[3],G[3])
        self.L=inverse5(s.diag(*([F[0]]*4)),s.diag(*([G[0]]*4)))
        self.H=inverse5(push(F)[1],push(G)[1])
    def initial(self,g):
        h=list(smooth(((1,0,1),(2,0,1),(3,0,-1))))
        for j in range(1,5):h[j]=(h[j][0]*Q(3,2),0)
        F=conv(h,g)
        Y=[Mat([[0]]*12+[[-x],[-F[j][0]]]+[[0]]*16)for j,(x,y)in enumerate(g)]
        ans=[]
        for k in range(5):
            V=moment(Y,self.w,k)
            C=columns(Y[k],{max(k-1,0):Q(1)})
            D=C+self.w[0]*V[0]+self.w[1]*V[1]
            A=V[0]+self.C0*C
            B=V[1]-self.C1*D
            assert not erase(self.w[0]*A+self.w[1]*B,6),('w',k)
            x,y=single(A,k),single(B,k)
            out=Mat(120,1)
            for i in range(30):
                p=i//6*24+i%6
                out[p,0]=x[i,0];out[p+6,0]=y[i,0]
            ans.append(out)
        return ans
    def periods(self,g):
        Y=self.initial(g);K=[]
        for k in range(5):
            C=columns(Y[k],{max(k-1,0):Q(1)})
            V=moment(Y,self.t,k)
            D=C+sum((a*v for a,v in zip(self.t,V)),Mat(120,12))
            ans=[stack(V[0]+self.L*C,6),stack(V[1]-self.H*D,6),stack(V[2],6)]
            assert not sum((a*v for a,v in zip(self.M[2],ans)),Mat(72,12)),('t',k)
            K.append(Mat(sum((v.tolist()for v in ans),[])))
        return K
def solveN(h):
    st=time.monotonic()
    start=rawN(h)
    print('rawN',len(start),round(time.monotonic()-st,2),usage(),flush=True)
    start=thin(start)
    print('thin',len(start),round(time.monotonic()-st,2),usage(),flush=True)
    start=compactN((p,k,col,q)for (p,k,col),q in start.items())
    raw=Gstage().integrate(start,True)
    del start
    print('compressed',len(raw),round(time.monotonic()-st,2),usage(),flush=True)
    total=defaultdict(Q)
    for a,c in PAIRS:
        for k,q in project(Nested(a,c),raw,smooth(((-2,0,1),))).items():total[k]+=q/6
    print('done',round(time.monotonic()-st,2),usage(),flush=True)
    return {k:q for k,q in total.items()if q}
def main():
    for k in map(int,sys.argv[1:]or (3,2)):
        for h in group(k,(TAGN,)):
            print(k,len(h[-1]),flush=True)
            t=solveN(h)
            print(formula(t)['0'],flush=True)
            write(k,TAGN,t)
if __name__=='__main__':main()
