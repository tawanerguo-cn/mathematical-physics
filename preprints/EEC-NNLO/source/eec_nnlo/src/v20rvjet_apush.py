"""Three consecutive Euler IBPs with moving roots u -> z -> t."""
from v20rvjet_acond import *
from v20rvjet_ibp import addterm
NQ=8
def ss(x):return Series([Q(str(x))],prec=NQ)
def delta(stage,i,j):
    if i>j:
        c,e=delta(stage,j,i);return -c,e
    if stage==0:
        return {(0,1):(-1,(0,)*6),(0,2):(-1,(0,0,1,0,0,0)),(0,3):(-1,(0,0,0,1,0,0)),
                (0,4):(-1,(-1,0,0,0,0,0)),(1,2):(1,(0,0,0,1,0,0)),(1,3):(1,(0,0,1,0,0,0)),
                (1,4):(-1,(-1,1,0,0,0,0)),(2,4):(-1,(-1,0,0,0,1,0)),(3,4):(-1,(-1,0,0,0,0,1))}[i,j]
    if stage==1:
        return {(0,1):(-1,(0,)*3),(0,2):(-1,(-1,0,0)),(0,3):(1,(-1,1,0)),(1,2):(-1,(-1,1,0)),(1,3):(1,(-1,0,0)),(2,3):(1,(-1,0,1))}[i,j]
    return i-j,()

@lru_cache(None)
def parts(stage,t):
    neg=[i for i,x in enumerate(t)if x<0]
    pos=[i for i,x in enumerate(t)if x>0]
    nil=(0,)*(6-3*stage)
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0]if neg else 0
        return {(i,t[i],nil):Q(1)}
    out=defaultdict(Q)
    def put0(w,m=nil,g=1):
        for (i,n,x),v in parts(stage,tuple(w)).items():out[i,n,add(m,x)]+=g*v
    if len(neg)>=2:
        i,j=neg[:2];c,x=delta(stage,i,j)
        w=list(t);w[j]+=1;put0(w,times(x,-1),Q(1,c))
        w[i]+=1;w[j]-=1;put0(w,times(x,-1),Q(-1,c))
    else:
        j=neg[0]if neg else 0
        i=next(i for i in pos if i!=j)
        c,x=delta(stage,j,i)
        w=list(t);w[i]-=1;put0(w,x,c)
        w[j]+=1;put0(w)
    return {k:q for k,q in out.items() if q}
def pushed_z(j):
    U,Y,M=system_u(j)
    n=M[0].rows
    B=boxmat()+[s.zeros(4)]
    E=[kron(a,s.eye(4))+kron(s.eye(n),b0)for a,b0 in zip(M,B)]
    E[0]+=2*s.eye(4*n);E[1]+=5*s.eye(4*n)
    root=E[2:];d=4*n
    E0=E[0]+E[4]+E[5]
    F=[s.diag(*(4*[v]))for v in (E0,E[1],s.zeros(d))]
    for i in range(4):
        for l in range(4):
            if i==l:continue
            for k,coeff in enumerate(delta(1,i,l)[1]):
                if coeff:
                    F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=coeff*root[l]
                    F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=coeff*root[l]
    return U,Y,root,F
class BoxEuler:
    def __init__(self,j):
        self.j=j
        U,Y,Z,T=pushed_z(j)
        self.U,self.Y,self.Z,self.T=U,Y,Z,T
        self.M=[tuple(map(mat,V))for V in (U,Z,T)]
    @lru_cache(None)
    def coeff(self,stage,i,n):
        M=self.M[stage];d=M[0].nrows()
        W=M[i]if n<0 else sum(M,Mat(d,d))
        D=-eye(d)/Q(n+1)
        tab=defaultdict(lambda:[Q(0)]*NQ)
        for j in range(1,NQ):
            for l,V in enumerate(M):
                if l==i:continue
                for a,row in enumerate((D*V).tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
            D=-D*W/Q(n+1)
        g=defaultdict(list)
        for (a,l,k),v in tab.items():g[a].append((l,k,Series(v,prec=NQ)))
        return g
    @lru_cache(None)
    def one(self,stage,i,n,k):
        d=self.M[stage][0].nrows()
        nil=(0,)*(6-3*stage)
        if n==-1:
            if stage!=0:return {(i*d+k,nil):ss(1)}
            return {(m,nil):ss(x)for m,x in enumerate(self.Y[i][k,:])if x}
        out={}
        for l,a,c in self.coeff(stage,i,n)[k]:
            w=[0]*len(self.M[stage]);w[i]=n+1;w[l]=-1
            for (h,m,x),g in parts(stage,tuple(w)).items():
                if h==i and m==n:
                    assert n>=0 and g==1 and x==nil
                    continue
                for (y,z),u in self.one(stage,h,m,a).items():
                    addterm(out,(y,add(x,z)),c*u*g)
        return {k:w for k,w in out.items() if w.length()}
    @lru_cache(None)
    def reduce(self,stage,powers,k):
        r={}
        if stage==0:
            p,q,a,c,v=powers if len(powers)==5 else (*powers[:2],0,0,powers[2])
            sg=sign(q+v+c);mul=(v,0,0,0,0,0)
            pp=(p,q,a,c,v)
        elif stage==1:
            p,q,v,w=powers
            sg=sign(q+v);mul=(v+w,0,0)
            pp=powers
        else:sg=sign(sum(powers[1:]));mul=();pp=powers
        for (i,n,x),g in parts(stage,pp).items():
            for (key,y),v in self.one(stage,i,n,k).items():
                addterm(r,(key,add(mul,add(x,y))),v*(sg*g))
        return {k:w for k,w in r.items() if w.length()}
    def process(self,terms,verbose=True):
        t=time.time()
        r=terms
        for stage in range(3):
            z={}
            for (powers,k,G),v in r.items():
                if not v.length():continue
                if stage==0:res,k=k%4,k//4
                nz=(6,2,0)[stage]
                for (key,y),w in self.reduce(stage,powers[nz:],k).items():
                    idx=key*4+res if not stage else key
                    p=powers[:nz]+((0,) if stage==1 else ())
                    addterm(z,(add(p,y),idx,G),v*w)
            r={k:v for k,v in z.items()if v.length()}
            if verbose:print(self.j,stage,len(r),min((v.valuation()for v in r.values()),default=0),round(time.time()-t,2),flush=True)
        return {(k,g):v for (p,k,g),v in r.items()}
    def clear(self):
        self.coeff.cache_clear();self.one.cache_clear();self.reduce.cache_clear()

