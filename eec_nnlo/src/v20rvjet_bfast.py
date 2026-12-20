"""Apply polynomial division before separating the two moving z poles."""
from v20rvjet_bweight import *
@lru_cache(None)
def divide(stage,t):
    if stage!=1 or t[0]<=0 or min(t[1:])>=0:return parts(stage,t)
    i=next(k for k in (2,1,3)if t[k]<0)
    c,p=delta(stage,i,0)
    v=list(t);v[0]-=1
    V={(k,n,add(q,p)):x*c for (k,n,q),x in divide(stage,tuple(v)).items()}
    v[i]+=1
    for k,x in divide(stage,tuple(v)).items():V[k]=V.get(k,Q(0))+x
    return {k:v for k,v in V.items()if v}
class FastBox(BoxAll):
    @lru_cache(None)
    def raw(self,stage,i):
        M=self.M[stage];d=M[0].nrows()
        W=M[i]if i>=0 else sum(M,Mat(d,d))
        D=eye(d)
        tab=defaultdict(lambda:[Q(0)]*NQ)
        for j in range(1,NQ):
            for l,V in enumerate(M):
                if l==i:continue
                for a,row in enumerate((D*V).tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
            D=D*W
        return tab
    @lru_cache(None)
    def coeff(self,stage,i,n):
        g=defaultdict(list)
        c=[Q(-1,n+1)**j for j in range(NQ)]
        for (a,l,k),v in self.raw(stage,i if n<0 else -1).items():
            if l!=i:g[a].append((l,k,Series([x*y for x,y in zip(v,c)],prec=NQ)))
        return g
    def clear(self):
        super().clear()
        self.raw.cache_clear()
def grouped(stage,E,X,verbose=True):
    # Bucket by decreasing distance from simple poles; the leading term
    # on the diagonal is solved once for all outer coefficients.
    t=time.time()
    work=defaultdict(dict)
    for (p,k,G),x in X.items():
        if not x.length():continue
        if stage==1:
            a,c,v,w=p[2:];sg=sign(c+v);mul=(p[0]+v+w,p[1],0)
            P=p[2:]
        else:
            P=p;mul=();sg=sign(p[1]+p[2])
        for (i,n,u),g in divide(stage,P).items():
            addterm(work[i,n],(add(mul,u),k,G),x*(sg*g))
    if verbose:print('partial',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    if stage==1:
        for key,A in work.items():work[key]=compress(A,2)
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
            for (h,m,r),g in divide(stage,tuple(V)).items():
                if h==i and m==n:continue
                assert abs(m+1)<abs(n+1)
                addterm(work[h,m],(add(p,r),k,G),x*g)
    if stage==1:out=compress(out,2)
    if verbose:print('out',stage,summary(out),round(time.time()-t,2),flush=True)
    return out


def process(E,T,tag,j):
    Y=stage0(E,T)
    if j==2 or (j==1 and tag.endswith('q')):
        assert all(k//4 != 3-j for p,k,G in Y)
    A=grouped(1,E,Y)
    D=grouped(2,E,A)
    stash(tag,j,D)
def boxwork(c,group):
    t=time.time()
    tag='b'+c+group
    T=None
    for j in range(3):
        if path(tag,j).exists():continue
        flip=int(group=='q')
        if T is None:
            T=initial(ordinary(c,group),flip)
            print('reduced',tag,summary(T),time.time()-t,flush=True)
        E=FastBox(j,flip)
        W=spread(T,j)
        print('spread',tag,j,summary(W),time.time()-t,flush=True)
        process(E,W,tag,j)
        E.clear()
        print('finished',tag,j,time.time()-t,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]or ['FFFq']:
        boxwork(name[:3],name[3:])

