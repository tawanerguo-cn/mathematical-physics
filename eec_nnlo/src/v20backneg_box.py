"""Non-beta X,t boxes and reducible pentagons; all residual X,Y boxes."""
from v20backneg_eval import *
if __name__=='__main__':install(865)
from v20backneg_euler import euler,integrate
from v20rvjet_rat import gamma,reg,combine,norm,R
norm0,G0=norm()
@cache
def pref(kind,a,c,d,v,L):
    if not kind:
        p=a+c-L
        q=d+v-L
        h,g=gamma(((L-v,-1),(p,1),(q,1)),((p+q,2),))
        ex=c-1,a+v-L-1,-v
    else:
        h,g=gamma(((L-a,-1),(L-v,-1),(a+v-L,1)))
        ex=d+v-L-1,c-1,a-L
    h*=norm0;g=combine(g,G0)
    return g,[(slot,r,s,h*z0)for (slot,r,s),z0 in euler(kind,*ex).items()]
def convert(u,tag,nu,l,h):
    n,S,F=tag
    Y={(i,j):(r,s)for i,j,r,s in F}
    kind=int(n==4 and S==(1,2))
    if S[0]>0 and not kind:
        Y={(n-1-j,n-1-i):v for (i,j),v in Y.items()}
        nu=nu[::-1]
    a,c,d,*T=[i+1 for i in nu]
    v=sum(T)
    U=Y[0,2]
    assert Y[0,3]==(0,0)
    if kind:
        assert Y[2,3]==U and Y[1,3]==(0,0)
        W=U
        k=1
    else:
        W=Y[1,3]
        if n==5:assert Y[1,4]==W and Y[0,4]==(0,0)
        k=prod_gamma(T)
    assert W in ((1,0),(0,1))
    # z=1-W, with W=t or 1-t for XY and Y or 1-Y for Xt.
    B=2 if u==1 else 1
    powers=(h[0]+(v-l)*U[0],h[1]+(v-l)*U[1])
    slopes=(U[0]-1,U[1]-B)
    shifts=(1,B)
    if W==(1,0):
        powers=powers[::-1];slopes=slopes[::-1];shifts=shifts[::-1]
    g,terms=pref(kind,a,c,d,v,l)
    return k,g,kind,powers,slopes+shifts,terms
def prod_gamma(t):
    return factorial(t[0]-1)*(factorial(t[1]-1)if len(t)>1 else 1)
@lru_cache(50000)
def series(v,w):
    a=P(list(v));d=P(list(w))
    i=next(k for k,x in enumerate(d.coeffs())if x)
    # b^4 times rational factor (including 1/(2h), but not 1/b^2).
    if i>4:assert not a.truncate(i-4)
    p=a.left_shift(4-i)if i<=4 else a.right_shift(i-4)
    return frac(p,d.right_shift(i),7)
@lru_cache(50000)
def parts(kind,a,c,d,v,l):
    g,t=pref(kind,a,c,d,v,l)
    return g,[(slot,r,s,series(tuple(q.u.coeffs()),tuple(q.v.coeffs())))for slot,r,s,q in t]
def candidate(u,tag):
    n,S,F=tag
    return (n==4 or (n==5 and u==1 and S!=(1,2,3)))and not chain(u,tag)
@cache
def take(u,tag):
    return candidate(u,tag)
def fold(u):
    out=defaultdict(P);t0=time.monotonic();cnt=Counter()
    for tag,c,v,l,h,p in data(u):
        if not take(u,tag):continue
        k,g,kind,powers,rates,T=convert(u,tag,v,l,h)
        cnt[tag]+=1
        p=p*k
        for slot,r,s,v0 in T:
            f=series(tuple(v0.u.coeffs()),tuple(v0.v.coeffs()))
            a=(powers[0]+r,powers[1]+s)
            out[c,kind,slot,a,rates,g]+=f.mul_low(p,7)
    gone={k:p for k,p in out.items()if p}
    print('fold',u,sum(cnt.values()),len(gone),Counter(next(i for i,x in enumerate(t.coeffs())if x)for t in gone.values()),round(time.monotonic()-t0),usage(),flush=True)
    return gone,cnt
def calc(u):
    D,cnt=fold(u)
    left=defaultdict(lambda:sy.S.Zero)
    for (c,kind,slot,powers,rates,g),p in D.items():
        for i,h in enumerate(p.coeffs()):
            if not h:continue
            for j in range(7-i):
                if not reg(g)[j]:continue
                left[c,kind,slot,powers,rates,i+j-6]+=sy.Rational(str(h))*reg(g)[j]
    ans=defaultdict(lambda:sy.S.Zero)
    for (c,kind,slot,powers,rates,i),p in left.items():
        if not p:continue
        for (q,b0),t in integrate(kind,slot,powers,rates,max(3,-1-i)).items():
            if i+b0<0:ans[c,i+b0,-q]+=p*t
    A=[[c,b0,h,str(sy.expand(v))]for (c,b0,h),v in sorted(ans.items())if sy.expand(v)]
    assert all(b0>=-5 for c,b0,h,v in A)
    d=dict(u=u,total=sum(cnt.values()),profiles=[[tag,n]for tag,n in cnt.items()],rows=A)
    (results/f'v20backneg_box{u}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('box',u,len(A),usage(),flush=True)
if __name__=='__main__':
    for u in (list(map(int,sys.argv[1:]))or(2,1)):calc(u)

