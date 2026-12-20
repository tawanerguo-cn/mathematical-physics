"""A or B pinched at a double angular pole. Restore the energy homogeneity before ray IBP."""
from v20rfdbl import *
from v20star import Star
from v20rayform import plus,Stage,Set,vectors
from v20treecalc import action,normalise,mzv
from v20raypush import forward
from v20jetdbl_general import close
from v20jetdbl_general_prepare import terminal
from flint import ctx,fmpq_series as Rat
from v20jetsch import gamma

def continued(n):
    if n>=1:return Rat(gamma(n).coeffs())
    z=Rat(gamma(1).coeffs())
    for k in range(n,1):z=z/Rat([k-2,-2])
    return z

class Shifted(Star):
    def expression(self,col,data):
        # Gamma(n-2h) can be shifted below n=1 at higher angular powers.
        V=defaultdict(Rat)
        for j,x,D,v,idx in data:
            a=self.n-sum(D);e=a-3
            c,h=self.bare(x,D,e)
            p=Rat([0]*j+[c*v])*continued(a)
            for k,y in self.angavg(D,e).items():V[plus(h,k)]+=p*y
        return {k:v for k,v in V.items()if v}

    def _bare(self,X,D,d):
        c,h=super()._bare(X,D,d)
        a,k=self.K.product([(self.norm,degree(self.I,self.J,X))])
        return a*c,plus(h,k)

def groups(N):
    T=defaultdict(list)
    for orig,I,J,c,j,x,d,v in rows(N,'one'):
        assert I in ((7,15),(11,15),(7,15,15),(11,15,15))
        p=tuple(j for j,a in enumerate(d)if a<0)
        T[c,I,p,J].append((j,x,d,v,orig))
    return dict(sorted(T.items()))

def prepare(key,V):
    ctx.cap=max(ctx.cap,13)
    c,I,p,J=key
    R=Shifted(I,p,J)
    D,E=R.lean(R.expression(c,V))
    choices=R.paths(D)
    signed=not choices
    if signed:
        assert I[0]==11 and p==(2,3) and set(J)<={7}
        order=(3,4,2,9,1,10)if J else(4,2,3,9,1,10)
    else:order=choices[0][1]
    return D,E,order,signed

def compute(key,V,show=False):
    c,I,p,J=key
    from v20rayaudit import audit
    reverse=I[0]==11 and p==(2,3) and not J
    work=[(j,(x,y,s,r),(d,a,f,e,m),q,k)for j,(x,y,r,s),(a,d,e,f,m),q,k in V] if reverse else V
    D,E,order,signed=prepare((c,(7,)+I[1:],p,J)if reverse else key,work)
    rays=audit(D,E,list(order),False)
    bad=[v for v in rays if v[1]==0 and v[2]<=0]
    if bad:raise ValueError((key,bad))
    n=len(order)+1
    Z=mzv(n)
    A=vectors(E,n)
    if show:print('path',order,signed,len(A),flush=True)
    extra={}
    if not signed:
        raw=action(D,A,order,Z,n,show)
    else:
        C=Z.base
        for i,j in enumerate(order):
            L=Stage(D,order[i:])
            if show:print('stage',j,len(A),L.n,L.s,L.flags,flush=True)
            if i==len(order)-1:break
            k=Set(D).lookup.get(L.x0)
            drop=k is None or all(u[k]>=0 for u in A)
            D,C=L.advance(C,Z,drop)
            A=forward(A,L)
        h=terminal(A,L,show)
        raw=close(L,C,Z,h,show=show,details=extra)
    W=normalise(raw,len(order))
    return dict(color=colors[c],I=I,p=p,J=J,count=len(V),order=order,signed=signed,reverse=reverse,ray_count=len(rays),bad_rays=bad,**extra,
                b={str(i):str(v)for i,v in W.items()if v})

def proportional(G):
    # Equal coefficient multisets up to an overall rational colour factor.
    seen={}
    rat={}
    for i,(key,V)in enumerate(G.items()):
        c,I,p,J=key
        v=V[0][3]
        pattern=(I,p,J,tuple((j,x,m,w/v,k)for j,x,m,w,k in V))
        if pattern in seen:
            ref,q=seen[pattern]
            rat[i]=(ref,v/q)
        else:seen[pattern]=(i,v)
    return rat

def run(N,indices,show=False,redo=False):
    st=monotonic()
    G=groups(N)
    ratios=proportional(G)
    for i,(key,V)in enumerate(G.items()):
        if indices and i not in indices:continue
        tag='one_'+str(i)
        if not redo and filename(N,tag).exists():continue
        print('start',i,key,len(V),flush=True)
        if i in ratios and filename(N,'one_'+str(ratios[i][0])).exists():
            from sympy import Rational,sympify,expand
            ref,q=ratios[i]
            out=load(N,'one_'+str(ref))
            out.update(color=colors[key[0]],proportional_to=ref,ratio=str(q))
            out['b']={k:str(expand(sympify(v)*Rational(str(q))))for k,v in out['b'].items()}
        else:
            out=compute(key,V,show)
        save(N,tag,out)
        print('done',i,out['b'].get('-3','0'),round(monotonic()-st,2),flush=True)

if __name__=='__main__':
    from v20rfguard import guard
    guard(970)
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int)
    p.add_argument('indices',nargs='*',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--list',action='store_true')
    p.add_argument('--redo',action='store_true')
    args=p.parse_args()
    if args.list:
        for i,(key,V)in enumerate(groups(args.N).items()):print(i,key,len(V))
    else:run(args.N,args.indices,args.show,args.redo)

