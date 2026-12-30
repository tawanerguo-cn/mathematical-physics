"""Box 57: divided difference at alpha0/(1-t)=alpha3/t.
The two faces share the same real interior finite part in w.
"""
from v20r00_box import *
from v20r00_paths import tops
from v20r00_fast import push

def chart2(N,E,side,mode):
    _,energy,J=setup(N,E,mode*4)
    f,t,p,w,r=ring().gens()[:5]
    A,B,C=1+f,1+t,1+p
    x,y,m=((p*f,p,A),(A,p,p*f),(p,A,p*f))[mode]
    G=(x*w+y if side else x+y)+w*r*A*C
    H=B+r*(w+t)
    mon=energy[:8]+[[(w,1)],[(r,1)],[(H,1),(B,-1)],[(G,1),(A*C,-1)],[(w-1,1)]]
    slopes=[2,2,1,2,2,0,0,0,0,1,-2,1,0]
    D=Counter()
    for k,(L,z)in enumerate(zip(mon,slopes)):
        if k==6 and 14 not in E or k==7 and 13 not in E:continue
        for pol,n in L:
            for f0,h in facts(pol):D[f0]+=h*z*n
    # The last integration uses the real Euler alphabet 0,1,-1 even if
    # the residue at -1 vanishes identically.
    D[fkey(w+1)]+=0
    return {k:Mat([[v]])for k,v in D.items()},mon,J
@lru_cache(None)
def candidates(N,E,side):
    opts=[]
    for mode in range(3):
        D,_,_=chart2(N,E,side,mode)
        K=frozenset(k for k in D if len(k)>1)
        for path,cost,sig in tops(K,(0,1,2,3,4)):
            if path[-1]!=3 or any(v!=(1,)for v in sig[:-1]):continue
            if sig[-1]!=(-1,1):continue
            opts.append((prod(cost),mode,path,cost))
    return sorted(opts)

def faces2(N,T,n):
    for u,lo,q in parent(N,T,n):
        k=1
        while q:
            for side in (0,1):
                g=q.subs({str(P0.u[2-side]):0})
                if g:yield side,u-k,k,lo,(-g if side else g)
            q=q.derivative(10)-q.derivative(9)
            k+=1

class Diag(Pack):
    def __init__(self,N,E,side):
        _,j,self.path,_=candidates(N,E,side)[0]
        self.D,mon,J=chart2(N,E,side,j)
        self.X=K=Set(self.D)
        self.J=K.product(J)[1]
        self.shift0=K.one[1];self.mapping=[]
        for i,L in enumerate(mon):
            if i==6 and 14 not in E or i==7 and 13 not in E:self.mapping.append([])
            else:
                c,x=K.product(L);assert c==1
                self.mapping.append([(j,h)for j,h in enumerate(x)if h])
    def project(self,items,side,n=0):
        T=defaultdict(Poly)
        for i,a,k,lo,p in items:
            if i!=side:continue
            for e,v in p.terms():
                d=plus(lo,tuple(map(int,e[:-1])))
                h=3+sum(d[8:])-2*a-k
                u=list(d[:8])
                u[0]-=k
                u[3]+=1+d[11]-a-k
                u[4]+=1+d[8]-a-k
                R1=1+d[8]+d[11]-a-k
                z=self.conv(tuple(u)+(d[8],R1,-h,-a,-k),True)
                j=int(e[-1])
                if j<=6:T[z,a]+=Poly([0]*j+[v])
        F=defaultdict(Poly)
        for (z,a),v in T.items():
            w=weight(a,0,0,0,True,n)*v
            if w:
                y=Series(w.u.coeffs(),prec=7)/Series(w.v.coeffs(),prec=7)
                F[z]+=Poly(y.coeffs())
        return {z:Mat([[v[i]]for i in range(7)])for z,v in F.items()if v}

def run2(i,n,check=False,show=False):
    assert i==57 and n>=-1
    N,E=list(groups())[i];T=raw(N,E,n)
    raw_loop.cache_clear();gc.collect()
    path=results/f'v20r00_{i:02d}_{n}.json'
    part=results/f'v20r00_diag_{i:02d}_{n}.json'
    rec=json.loads(part.read_text(encoding='utf8'))if part.exists()and not check else {}
    start=time.monotonic()
    for c in sorted(set(k[0]for k in T)):
        sub={k:v for k,v in T.items()if k[0]==c}
        for h in range(min(k[1][0]for k in sub),n+1):
            tag=f'{c}_{h}'
            if tag in rec:continue
            if not check and h<n:
                old=results/f'v20r00_{i:02d}_{max(-1,h)}.json'
                if old.exists():
                    rows=json.loads(old.read_text(encoding='utf8'))['terms']
                    rec[tag]=[r for r in rows if r[0]==colors[c]and r[1]==h]
                    continue
            Z=defaultdict(int)
            U=list(faces2(N,sub,h))
            if show:print('nodes',len(U),sum(len(q)for *_,q in U),flush=True)
            for side in range(2):
                B=Diag(N,E,side)
                A=B.project(U,side,h)
                if not A:continue
                y,_=push(B.D,A,B.path,show,matched=True)
                for j,v in y.items():Z[j]+=sy.sympify(v)
            rec[tag]=[[colors[c],h,0,k,str(sy.expand(v))]for k,v in Z.items()if sy.expand(v)]
            print('diag',i,tag,len(sub),len(rec[tag]),round(time.monotonic()-start,2),flush=True)
            if not check:persist(part,rec)
    terms=sorted(r for row in rec.values()for r in row)
    if check:
        ref=json.loads(path.read_text(encoding='utf8'))['terms']
        D=defaultdict(int)
        for sign,tab in [(1,terms),(-1,ref)]:
            for c,h,_,j,v in tab:D[c,h,j]+=sign*sy.sympify(v)
        mismatch={k:sy.expand(v)for k,v in D.items()if sy.expand(v)}
        print('diagcheck',i,n,len(ref),len(mismatch),flush=True)
        assert not mismatch,list(mismatch.items())[:3]
        return len(ref)
    persist(path,dict(N=N,E=E,ids=[g for g,*_ in groups()[N,E]],plan=[candidates(N,E,j)[0]for j in range(2)],limit=n,terms=terms))
    from v20r00_sum import merge
    merge(n)
    angular.cache_clear();gc.collect()

if __name__=='__main__':
    import argparse
    from v20rfguard import guard
    args=argparse.ArgumentParser()
    args.add_argument('--check',action='store_true')
    args.add_argument('--show',action='store_true')
    args.add_argument('-n',type=int,default=0)
    a=args.parse_args()
    guard(850)
    if a.check:
        n=run2(57,-1,True,a.show)
        persist(results/'v20r00_diag_check.json',dict(group=57,through_n=-1,count=n,difference=[],
            method='Five axes and a matched finite part vs. six direct axes, all color and b powers'))
    else:run2(57,a.n,False,a.show)
