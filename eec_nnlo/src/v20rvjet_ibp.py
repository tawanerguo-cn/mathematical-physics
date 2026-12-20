"""Two Euler integrations in the canonical 0,1,1/t and 0,1 alphabets."""
from v20rvjet_period import *
from collections import Counter
precision=N+1
def addterm(D,k,v):
    if k in D:D[k]+=v
    else:D[k]=v
def ser(c):return Series([Q(str(c))],prec=precision)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def times(a,n):return tuple(i*n for i in a)
def sign(n):return 1 if n%2==0 else -1
@lru_cache(None)
def partial(t):
    neg=[i for i,x in enumerate(t)if x<0]
    pos=[i for i,x in enumerate(t)if x>0]
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0]if neg else 0
        return {(i,t[i],(0,0)):1}
    out=Counter()
    def delta(i,j):
        if i>j:
            c,x=delta(j,i)
            return -c,x
        return {(0,1):(-1,(0,0)),(0,2):(-1,(-1,0)),(1,2):(-1,(-1,1))}[i,j]
    def put0(w,m=(0,0),g=1):
        for (i,n,x),v in partial(tuple(w)).items():out[i,n,add(m,x)]+=g*v
    if len(neg)>=2:
        i,j=neg[:2];c,x=delta(i,j)
        w=list(t);w[j]+=1;put0(w,times(x,-1),c)
        w[i]+=1;w[j]-=1;put0(w,times(x,-1),-c)
    else:
        j=neg[0]if neg else 0
        i=next(i for i in pos if i!=j)
        c,x=delta(j,i)
        w=list(t);w[i]-=1;put0(w,x,c)
        w[j]+=1;put0(w)
    return {k:q for k,q in out.items() if q}

class Euler:
    def __init__(self,kind,slopes,exp):
        self.id=kind,slopes,exp
        U,F=system(*self.id)
        self.dim=U[0].rows
        self.U=U
        self.M=[tuple(map(mat,U)),tuple(map(mat,push(U,F)if exp[-1]else F))]
        self.alternative=not exp[-1]
        if U[2].det()!=0:self.mapping=(-U[2].inv()*U[0].row_join(U[1])).tolist()
        else:self.mapping=(-U[1].inv()*U[0].row_join(U[2])).tolist()
    @lru_cache(None)
    def coeff(self,stage,i,n):
        M=self.M[stage]
        d=M[0].nrows()
        I=eye(d)
        W=M[i]if n<0 else sum(M,Mat(d,d))
        D=-I/Q(n+1)
        denom=Q(n+1)
        tab=defaultdict(lambda:[Q(0)]*(N+1))
        for j in range(1,N+1):
            for l,V in enumerate(M):
                if l==i:continue
                for a,row in enumerate((D*V).tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
            D=-D*W/denom
        g=defaultdict(list)
        for (a,l,k),v in tab.items():g[a].append((l,k,Series(v,prec=precision)))
        return g
    @lru_cache(None)
    def one(self,stage,i,n,k):
        d=self.dim*(stage+1)
        if n==-1:
            if stage==0 and self.alternative:i=(0,2,1)[i]
            if i<2:return {(i*d+k,(0,0)):ser(1)}
            assert stage==0 and self.mapping is not None
            return {(l,(0,0)):ser(v)for l,v in enumerate(self.mapping[k])if v}
        out={}
        for l,a,c in self.coeff(stage,i,n)[k]:
            w=[0]*len(self.M[stage]);w[i]=n+1;w[l]=-1
            for (h,m,x),g in partial(tuple(w)).items():
                if h==i and m==n:
                    assert n>=0 and g==1 and x==(0,0)
                    continue
                for (y,z),u in self.one(stage,h,m,a).items():
                    addterm(out,(y,add(x,z)),c*u*g)
        return {k:w for k,w in out.items() if w.length()}
    @lru_cache(None)
    def reduce(self,stage,powers,k):
        r={}
        # u^a (1-u)^b (1-tu)^c; or t^a (1-t)^b
        sc=sign(sum(powers[1:]))
        mul=(powers[2],0)if stage==0 else (0,0)
        for (i,n,x),g in partial(powers).items():
            for (key,y),v in self.one(stage,i,n,k).items():
                addterm(r,(key,add(mul,add(x,y))),v*(sc*g))
        return {k:w for k,w in r.items() if w.length()}
    def process(self,terms):
        r={};z={}
        for (powers,k,G),v in terms.items():
            if not v:continue
            assert v.val()>=3-N,(v.val(),v)
            s0=v.series(3)
            v=Series([Q(str(s0.get(j,0)))for j in range(3-N,4)],prec=precision)
            for (key,y),w in self.reduce(0,powers[2:],k).items():
                addterm(r,(add(powers[:2],y),key,G),w*v)
        for (powers,k,G),v in r.items():
            if not v.length():continue
            for (key,y),w in self.reduce(1,powers,k).items():
                assert not any(y)
                addterm(z,(key,G),v*w)
        return {k:R(P(v.coeffs()),P([0]*(N-3)+[1]))for k,v in z.items()if v.length()}

def finish(table,verbose=False):
    out=defaultdict(lambda:s.S.Zero)
    for key,terms in table.items():
        if not terms:continue
        E=Euler(*key)
        u=E.process(terms)
        if verbose:print('IBP',key,len(terms),len(u),min((w.val()for w in u.values()),default=0),flush=True)
        if not u:continue
        K=period(*key)
        for (a,g),v in u.items():
            w=v.series(3)
            if not w:continue
            assert min(w)>=3-N,(key,a,g,w)
            for m in range(0,4-min(w)):
                t=sum(reg(g)[i]*K[m-i][a]for i in range(m+1))
                for n,c in w.items():
                    if n+m<=3:out[n+m-2]+=t*c
    return {j:s.expand(v)for j,v in sorted(out.items())}

