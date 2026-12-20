"""Auxiliary partial fraction of 1/((u-z)(1-u-z)), eliminated algebraically."""
from v20rvjet_bpoly import *
A=ring.get(('t','r','z','s','v','w','h','b'))
maps=maps[:-1]+(1-2*z0,b0)
def delta0(stage,i,j):
    assert stage==0
    if (i,j)==(2,3):return -1,(0,)*6+(1,)
    if (i,j)==(3,2):return 1,(0,)*6+(1,)
    c,x=delta(stage,i,j)
    return c,x+(0,)
@lru_cache(None)
def parts0(stage,t):
    neg=[i for i,x in enumerate(t)if x<0]
    pos=[i for i,x in enumerate(t)if x>0]
    nil=(0,)*7
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0]if neg else 0
        return {(i,t[i],nil):Q(1)}
    out=defaultdict(Q)
    def put0(w,m=nil,g=1):
        for (i,n,x),v in parts0(stage,tuple(w)).items():out[i,n,add(m,x)]+=g*v
    if len(neg)>=2:
        i,j=neg[:2];c,x=delta0(stage,i,j)
        w=list(t);w[j]+=1;put0(w,times(x,-1),Q(1,c))
        w[i]+=1;w[j]-=1;put0(w,times(x,-1),Q(-1,c))
    else:
        j=neg[0]if neg else 0
        i=next(i for i in pos if i!=j)
        c,x=delta0(stage,j,i)
        w=list(t);w[i]-=1;put0(w,x,c)
        w[j]+=1;put0(w)
    return {k:q for k,q in out.items() if q}
class Collision(PolyBox):
    @lru_cache(None)
    def one(self,stage,i,n,k):
        d=self.M[stage][0].nrows()
        nil=(0,)*7
        if n==-1:
            if stage!=0:return {(i*d+k,nil):ss(1)}
            return {(m,nil):ss(x)for m,x in enumerate(self.Y[i][k,:])if x}
        out={}
        for l,a,c in self.coeff(stage,i,n)[k]:
            w=[0]*len(self.M[stage]);w[i]=n+1;w[l]=-1
            for (h,m,x),g in parts0(stage,tuple(w)).items():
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
            sg=sign(q+v+c);mul=(v,0,0,0,0,0,0)
            pp=(p,q,a,c,v)
        elif stage==1:
            p,q,v,w=powers
            sg=sign(q+v);mul=(v+w,0,0)
            pp=powers
        else:sg=sign(sum(powers[1:]));mul=();pp=powers
        for (i,n,x),g in parts0(stage,pp).items():
            for (key,y),v in self.one(stage,i,n,k).items():
                addterm(r,(key,add(mul,add(x,y))),v*(sg*g))
        return {k:w for k,w in r.items() if w.length()}
@lru_cache(None)
def mono(p):
    return prod((a**n for a,n in zip(maps,p)if n),start=C.constant(1))
def recenter(L):
    # L: list of (powers, coefficient in Q[[b]]).
    a=tuple(map(min,zip(*(p for p,x in L))))
    D={}
    for p,x in L:
        q=tuple(i-j for i,j in zip(p,a))
        for k,v in enumerate(x.coeffs()):
            if v:D[q+(k,)]=v
    return a,A.from_dict(D).compose(*maps)
def mergepoly(L):
    a=tuple(map(min,zip(*(p for p,x in L))))
    return a,sum((mono(tuple(i-j for i,j in zip(p,a)))*x for p,x in L),C.constant(0))
def unpoly(a,W):
    L=defaultdict(lambda:[Q(0)]*NQ)
    for (t,z,b),v in W.terms():
        if b<NQ:L[t,z][b]=v
    for (t,z),v in L.items():yield add(a,(t,0,z,0,0,0)),Series(v,prec=NQ)
def convert(M):
    by=defaultdict(list)
    for (slot,delta),w in M.items():
        if w.length():by[slot].append((delta,w))
    return [(i,*recenter(U))for i,U in by.items()]
class Special(Collision):
    @lru_cache(None)
    def poly0(self,p,k):return convert(self.reduce(0,p,k))
    def clear(self):
        super().clear()
        self.poly0.cache_clear()
def polyzero(E,T):
    t=time.time()
    Y=defaultdict(list)
    # Expand (1-u) once in order to group many coincident u propagators.
    W=defaultdict(list)
    for (p,k,g),x in compress(T,0).items():W[p[6:],k,g].append((p[:6]+(0,),x))
    for (p,k,g),L in W.items():
        a,M=recenter(L)
        for slot,delta,w in E.poly0(p,k//4):
            Y[slot*4+k%4,g].append((add(a,delta),M*w))
    Z={}
    for (k,g),L in Y.items():
        p,W0=mergepoly(L)
        if p[-1]<0:
            W0=W0%(b0**NQ)
            W0,R0=divmod(W0,(1-2*z0)**(-p[-1]))
            assert not R0,(k,g,p,len(R0))
        elif p[-1]:W0*= (1-2*z0)**p[-1]
        for a,M in unpoly(p[:-1],W0):Z[a,k,g]=M
    print('sparse',summary(Z),time.time()-t,flush=True)
    return Z
def collide(c,E,j,op):
    t=time.time()
    tag=word(c,E)
    D=initial(pentagons(c,E,j),13 in E)
    T=spread(D,j)
    print('pent',tag,j,summary(T),time.time()-t,flush=True)
    if not T:return {}
    Y=polyzero(op,T)
    if j==2 or (j==1 and tag.endswith('q')):
        assert all(k//4 != 3-j for p,k,G in Y)
    H=polyone(op,Y)
    return grouped(2,op,H)
def special_cases():
    from v20rvjet_ball import proportional
    for c,E,d,q in proportional():
        if E not in ((3,9,11),(5,9,13)):continue
        tag=word(c,E)
        if path(tag,2).exists():continue
        if c==d:
            op=Special(2,int(13 in E))
            D=collide(c,E,2,op)
            op.clear()
        else:
            V=readstash(word(d,E),2)
            D={((),k,g):v*q for (k,g),v in V.items()}
        assert all(v.valuation()>=1 for v in D.values()if v.length())
        stash(tag,2,D)
if __name__=='__main__':special_cases()

