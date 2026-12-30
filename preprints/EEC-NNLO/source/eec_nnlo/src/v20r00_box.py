"""Positive endpoint derivative for the hard 00 box groups 48,49,50,61."""
from v20r00_chart import *
from v20r00_pack import Pack,Set,Ctx
from v20r00_taylor import angular,raw,Poly,plus,colors,results
from v20rvjet_rat import R,b,Series,poch,reg,gamma,s as sy
import v20rmv_pinch as P0
from v20r00_fast import push
from v20kernel import raw_loop
from math import factorial
import gc,time,json
from v20r00_parts import persist

@lru_cache(None)
def chart(N,E,side,mode):
    _,energy,J=setup(N,E,mode*4)
    f,t,p,r,s=ring().gens()[:5]
    A,B,C=1+f,1+t,1+p
    x,y,m=((p*f,p,A),(A,p,p*f),(p,A,p*f))[mode]
    chain=N[2]==5
    assert N in ((0,1,7,15),(0,4,7,15),(0,4,5,15))
    # Write T=t/(1+t), c=1-T. D=T*r, C(alpha2)=1.
    # Q = [u + (1-W)r], F(upper)-F(lower) = B0*T*Q.
    W=(m+y)*B if N[1]==1 else x+y
    u=x if chain or N[1]==1 else x+y
    Q=(u*B+(A*B*C-W)*r)
    mon=energy[:8]
    if chain:
        # B0=c*s. H=(B+t*r+s)/B. G_lo=r(c*s*P+y), G_hi=s*x+r*s+r*y
        H=B+t*r+s
        G=(s*x+r*s*A*C+r*y)*B if side else r*(s*(x+y)+y*B)
        mon=mon+[[(s,1)],[(r,1)],[(H,1),(B,-1)],[(G,1),(A*B*C,-1)],[(Q,1),(A*B*C,-1)]]
        slopes=[2,2,1,2,2,0,0,0,0,0,-2,1,0]
    else:
        # B0=s. Its integral gives a beta function and (1+T*r)^(integer-b).
        H=B+t*r
        G=(x+y+r*A*C)*B if side else r*W+(y*B if N[1]==1 else 0)
        mon=mon+[[],[(r,1)],[(H,1),(B,-1)],[(G,1),(A*B*C,-1)],[(Q,1),(A*B*C,-1)]]
        slopes=[2,2,1,2,1,0,0,0,0,0,-1,1,0]
    D=Counter()
    for k,(L,z)in enumerate(zip(mon,slopes)):
        if k==6 and 14 not in E or k==7 and 13 not in E:continue
        for pol,n in L:
            for f0,w in facts(pol):D[f0]+=w*z*n
    return {k:Mat([[v]])for k,v in D.items()},mon,J

@lru_cache(None)
def plan(N,E,side):
    choices=[]
    for j in range(3):
        D,_,_=chart(N,E,side,j)
        K=frozenset(k for k in D if len(k)>1)
        n=4+int(N[2]==5)
        p=order(K,tuple(range(n)),True,True)
        if p:
            path,cost=p
            choices.append((prod(cost),j,path))
    return min(choices)if choices else None

@lru_cache(None)
def angular_denominator(n):
    # The source has at most two explicit factors 1/T3. Through z^n,
    # every angular moment denominator (1+b)_r divides (1+b)_{n+2}.
    return prod((Poly([j,1])for j in range(1,max(2,n+2)+1)),start=Poly([1]))

def parent(N,T,n):
    """Keep the powers of all four alpha variables before choosing the pivot."""
    G=defaultdict(dict)
    common=angular_denominator(n)
    for (c,E,V,d),w in T.items():
        assert E[0]>=-2
        if E[0]>n:continue
        for j,a in enumerate(w.coeffs()):
            if a:G[E,d][(0,)*8+V+(0,j)]=a
    pieces=defaultdict(list)
    cache={}
    for (E,d),row in G.items():
        q=P0.Qctx.from_dict(row)
        if E not in cache:
            B=defaultdict(list);cache[E]=[]
            for (j,key),w in angular(N,E,n-E[0]).items():
                f,r=divmod(w.u*common,w.v)
                assert not r
                B[j].append((key+(0,),f))
            for j,L in B.items():
                lo=tuple(map(min,zip(*(k[:8]for k,v in L))))+(0,)*5
                w=P0.Qctx.from_dict({tuple(i-o for i,o in zip(k,lo))+(a,):z for k,v in L for a,z in enumerate(v.coeffs())if z})
                cache[E].append((j,lo,w))
        for j,lo,w in cache[E]:pieces[d+j].append((lo,q*w))
    for u,L in pieces.items():
        lo,p=P0.normalize(L)
        if p:yield u,*P0.compress(lo,p)

def faces(N,T,n):
    for u,lo,q in parent(N,T,n):
        k=1
        while q:
            for side in (0,1):
                g=q.subs({str(P0.u[side]):0})
                if g:yield side,u-k,k,lo,(-g if side else g)
            q=q.derivative(8)-q.derivative(9)
            k+=1

@lru_cache(None)
def weight(a,k,z,h,chain,n=0):
    # Common regular factor Gamma(1-b), and if no CD mass,
    # additional Gamma(1+b)^2/Gamma(1+2b). Include one b per possible pole.
    w=poch(a,-1)*b/R(angular_denominator(n))
    if not chain:
        left=z-a+1
        w*=b*poch(left,1)*poch(h-left,1)/poch(h,2)
    return w

class Box(Pack):
    def __init__(self,N,E,side):
        self.N=N;self.E=E
        cost,j,self.path=plan(N,E,side)
        self.D,mon,J=chart(N,E,side,j)
        self.X=K=Set(self.D)
        self.J=K.product(J)[1]
        self.shift0=K.one[1];self.mapping=[]
        for i,L in enumerate(mon):
            if i==6 and 14 not in E or i==7 and 13 not in E:self.mapping.append([])
            else:
                c,x=K.product(L);assert c==1
                self.mapping.append([(j,h)for j,h in enumerate(x)if h])
    def project(self,items,side,n=0):
        chain=self.N[2]==5
        T=defaultdict(Poly)
        for i,a,k,lo,p in items:
            if i!=side:continue
            for e,v in p.terms():
                d=plus(lo,tuple(map(int,e[:-1])))
                Y=d[8]+d[9]
                r=d[11]
                h=3+Y+d[10]+r-2*a-k
                u=list(d[:8])
                u[3]+=1+r-a-k
                if chain:u[4]+=1+Y-a
                M=-h if chain else Y-a+1-h
                z=self.conv(tuple(u)+(Y,r,M,-a,-k),True)
                j=int(e[-1])
                if j<=6:T[z,a,k,Y,h]+=Poly([0]*j+[v])
        F=defaultdict(Poly)
        for (z,a,k,Y,h),v in T.items():
            w=weight(a,k,Y,h,chain,n)*v
            if w:
                y=Series(w.u.coeffs(),prec=7)/Series(w.v.coeffs(),prec=7)
                F[z]+=Poly(y.coeffs())
        return {z:Mat([[v[i]]for i in range(7)])for z,v in F.items()if v}
def color(N,E,T,n,show=False):
    nodes=list(faces(N,T,n))
    extra=int(N[2]!=5)
    ans=defaultdict(int)
    if show:print('nodes',len(nodes),sum(len(p)for _,_,_,_,p in nodes),flush=True)
    for side in range(2):
        U=Box(N,E,side)
        A=U.project(nodes,side,n)
        if not A:continue
        Y,_=push(U.D,A,U.path,show,extra=extra)
        for j,q in Y.items():ans[j]+=sy.sympify(q)
    if extra:
        corr=reg(gamma(((1,1),(1,1)),((1,2),))[1])
        ans={j:sum(ans[j-i]*corr[i] for i in range(j+7))for j in range(-6,1)}
    return {j:str(v)for j,q in ans.items()if(v:=sy.expand(q))}

def run(i,n=0,check=False,show=False):
    N,E=list(groups())[i]
    path=results/f'v20r00_{i:02d}_{n}.json'
    part=results/f'v20r00_box_{i:02d}_{n}.json'
    T=raw(N,E,n)
    raw_loop.cache_clear();gc.collect()
    rec=json.loads(part.read_text(encoding='utf8'))if part.exists()and not check else {}
    start=time.monotonic()
    for c in sorted(set(k[0]for k in T)):
        sub={k:q for k,q in T.items()if k[0]==c}
        for h in range(min(k[1][0]for k in sub),n+1):
            tag=f'{c}_{h}'
            if tag in rec:continue
            if not check and h<n:
                old=results/f'v20r00_{i:02d}_{max(-1,h)}.json'
                if old.exists():
                    rows=json.loads(old.read_text(encoding='utf8'))['terms']
                    rec[tag]=[r for r in rows if r[0]==colors[c]and r[1]==h]
                    continue
            y=color(N,E,sub,h,show)
            rec[tag]=[[colors[c],h,0,k,v]for k,v in y.items()]
            print('box',i,tag,len(sub),y,round(time.monotonic()-start,2),flush=True)
            if not check:persist(part,rec)
    terms=sorted(r for row in rec.values()for r in row)
    if check:
        ref=json.loads(path.read_text(encoding='utf8'))['terms']
        D=defaultdict(int)
        for sign,tab in [(1,terms),(-1,ref)]:
            for c,h,_,j,v in tab:D[c,h,j]+=sign*sy.sympify(v)
        mismatch={k:sy.expand(v)for k,v in D.items()if sy.expand(v)}
        print('boxcheck',i,n,len(ref),len(mismatch),flush=True)
        assert not mismatch,list(mismatch.items())[:3]
        return len(ref)
    persist(path,dict(N=N,E=E,ids=[g for g,*_ in groups()[N,E]],plan=[plan(N,E,i)for i in range(2)],limit=n,terms=terms))
    from v20r00_sum import merge
    merge(n)
    angular.cache_clear();gc.collect()

if __name__=='__main__':
    for i in [48,49,50,57,58,59,61]:
        N,E=list(groups())[i]
        print(i,N,E,[plan(N,E,j)for j in (0,1)],flush=True)
