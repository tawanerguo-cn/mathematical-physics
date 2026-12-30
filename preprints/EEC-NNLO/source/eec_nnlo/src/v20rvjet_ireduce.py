"""Moving-root Euler recurrence for the i=1 triangle. The last pole is at t=1/2."""
from v20rvjet_ibnd import *
@lru_cache(None)
def parts(stage,t):
    neg=[i for i,x in enumerate(t)if x<0]
    pos=[i for i,x in enumerate(t)if x>0]
    nil=(0,)*(7 if stage==0 else 6-3*stage)
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0]if neg else 0
        return {(i,t[i],nil):Q(1)}
    out=defaultdict(Q)
    def put0(w,m=nil,g=1):
        for (i,n,x),v in parts(stage,tuple(w)).items():out[i,n,add(m,x)]+=g*v
    if len(neg)>=2:
        i,j=neg[:2];c,x=diffroot(stage,i,j)
        w=list(t);w[j]+=1;put0(w,times(x,-1),Q(1)/c)
        w[i]+=1;w[j]-=1;put0(w,times(x,-1),Q(-1)/c)
    else:
        j=neg[0]if neg else 0
        i=next(i for i in pos if i!=j)
        c,x=diffroot(stage,j,i)
        w=list(t);w[i]-=1;put0(w,x,c)
        w[j]+=1;put0(w)
    return {k:q for k,q in out.items() if q}

class IEuler:
    def __init__(self,j):
        self.j=j
        U,Y,Z,T=us(j,True)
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
        nil=(0,)*(7 if stage==0 else 6-3*stage)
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
    def reduce(self,powers,k):
        r={}
        sg=sign(sum(powers[1:]))
        for (i,n,x),g in parts(0,powers).items():
            for (key,y),v in self.one(0,i,n,k).items():
                addterm(r,(key,add(x,y)),v*(sg*g))
        return {k:w for k,w in r.items() if w.length()}
    def clear(self):
        self.coeff.cache_clear();self.one.cache_clear();self.reduce.cache_clear()

def diffroot(stage,i,j):
    if not stage and {i,j}=={2,3}:return (1 if i==3 else -1, (0,)*6+(1,))
    c,m=deltai(stage,i,j)
    return c,m if stage else (*m,0)
def grouped(stage,E,X,verbose=True):
    # Bucket by decreasing distance from simple poles; the leading term
    # on the diagonal is solved once for all outer coefficients.
    t=time.time()
    work=defaultdict(dict)
    for (p,k,G),x in X.items():
        if not x.length():continue
        if stage==1:
            a,c,v,w=p[2:];sg=sign(c+v);mul=(p[0]+v,p[1],w)
            P=p[2:]if len(E.Z)==4 else p[2:5]
            assert len(E.Z)==4 or w==0
        else:
            P=p;mul=();sg=sign(p[1]+p[2])*Q(2)**p[2]
        for (i,n,u),g in parts(stage,P).items():
            addterm(work[i,n],(add(mul,u),k,G),x*(sg*g))
    if verbose:print('partial',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    if stage==1:
        for key,A in work.items():work[key]=compact(A,2)
    if verbose:print('kept',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    out={}
    d=E.M[stage][0].nrows()
    while work:
        i,n=max(work,key=lambda q:abs(q[1]+1))
        T=work.pop((i,n))
        if n==-1:
            for (p,k,G),x in T.items():
                if x.length():addterm(out,(p,k+i*d,G),x)
            continue
        # One IBP step. Solve (n+1+bR) in a truncated series.
        coeff=E.coeff(stage,i,n)
        pair={}
        for (p,k,G),x in T.items():
            if not x.length():continue
            for l,j,c in coeff[k]:
                addterm(pair,(p,l,j,G),x*c)
        for (p,l,k,G),x in pair.items():
            if not x.length():continue
            V=[0]*len(E.M[stage]);V[i]=n+1;V[l]=-1
            for (h,m,r),g in parts(stage,tuple(V)).items():
                if h==i and m==n:continue
                assert abs(m+1)<abs(n+1)
                addterm(work[h,m],(add(p,r),k,G),x*g)
    if stage==1:out=compact(out,2)
    if verbose:print('out',stage,summary(out),round(time.time()-t,2),flush=True)
    return out


def lower_power(S,i,poly):
    D=defaultdict(dict);lo={}
    for (p,k,g),x in S.items():
        if x.length():
            D[p[i]][p,k,g]=x
            lo[k,g]=min(lo.get((k,g),p[i]),p[i])
    R={}
    while D:
        h=max(D);T=D.pop(h)
        for (p,k,g),v in T.items():
            if not v.length():continue
            if h==lo[k,g]:R[p,k,g]=v
            else:
                for m,a in poly:
                    z=list(p);z[i]-=1
                    for q in a:z[q]+=1
                    addterm(D[h-1],(tuple(z),k,g),v*m)
    return R
def compact(S,stage):
    if stage==2:
        S=lower_power(S,2,[(1,()),(-2,(0,))])
        return lower_power(S,1,[(1,()),(-1,(0,))])
    if stage==0:
        S=lower_power(S,7,[(1,()),(-1,(6,))])
    else:
        S=lower_power(S,6,[(1,()),(-2,(2,))])
    S=lower_power(S,5,[(1,(0,)),(1,(2,)),(-2,(0,2))])
    S=lower_power(S,4,[(1,()),(-1,(0,2))])
    S=lower_power(S,3,[(1,()),(-1,(2,))])
    S=lower_power(S,1,[(1,()),(-1,(0,))])
    if stage==0:return S
    # Divide the apparent factors 1-2u exactly.
    W=defaultdict(dict);out={}
    for (p,k,g),v in S.items():
        if not v.length():continue
        *t,c=p
        z=t[2];t[2]=0
        W[tuple(t),c,k,g][z]=v
    for (p,c,k,g),row in W.items():
        while c<0:
            x=ss(0);r={}
            for i in range(min(row),max(row)+1):
                x=row.get(i,ss(0))+x*2
                if x.length():r[i]=x
            assert not x.length(),('nonremovable',p,c,k,x)
            c+=1;row=r
        assert c==0
        for i,v in row.items():
            t=list(p);t[2]=i;out[tuple(t),k,g]=v
    return out
def first(E,T):
    t=time.time()
    T=compact(T,0)
    print('in',summary(T),time.time()-t,flush=True)
    R={}
    for (p,k,g),x in T.items():
        if not x.length():continue
        for (key,y),w in E.reduce(p[6:],k//6).items():
            addterm(R,(add((*p[:6],0),y),6*key+k%6,g),x*w)
    print('raw',summary(R),time.time()-t,flush=True)
    S=compact(R,1)
    print('full',summary(S),time.time()-t,flush=True)
    return S
