"""One more q coefficient on the free axis and finite CDR moments."""
from v20backneg_box import *
if __name__=='__main__':install(865)
from v20backneg_euler import expanded
ZETA=(*Z,sy.zeta(5),sy.zeta(2)*sy.zeta(3))
@lru_cache(1024)
def regs(v):
    # Remaining regular gamma logs as polynomials of q.
    h=[]
    for m in range(2,6):
        q=Q((-1)**m,m)
        g=sum(((P([a,k])**m)*s for a,k,s in v),P())
        h.append((g+(-1)**m-1-2**m-(-2)**m)*q)
    a,c,d,e=h
    return [(0,0,P([1])),(2,1,a),(3,2,c),(4,3,d*Q(2,5)+a*a/2),(5,4,e),(5,5,a*c)]
@lru_cache(30000)
def regular(g,j):
    # q is independent of the b expansion. Power corrections of the smooth
    # end are included through second derivative when an explicit 1/q occurs.
    p=P([1]);d=P([2,2]);bval=-j;pole=0
    f=Counter();r=Counter()
    for i,a,k,s in g:
        r[a,k]+=s
        if i>0:
            for x in range(1,i):f[x,a,k]+=s
        else:
            for x in range(i,1):f[x,a,k]-=s
    L1=P();L2=P()
    for (x,a,k),s in f.items():
        if not s:continue
        if not x:
            bval+=s
            if a:
                t=P([a]);y=P([Q(k,a)])
            else:
                if not k:
                    if s>0:return ()
                    raise ValueError(('unregulated',g))
                pole-=s
                t=P([k]);y=P()
        else:
            t=P([x,a]);y=frac(P([0,k]),t,6)if k else P()
        if y:
            L1+=s*y;L2+=s*y.mul_low(y,6)
        if s>0:p=p.mul_low(t**s,6)
        else:d=d.mul_low(t**(-s),6)
    if pole< -1:return ()
    assert pole in (-1,0,1)and bval>=-5,(g,pole,bval)
    u=frac(p,d,6)
    terms=[u,u.mul_low(L1,6),u.mul_low(L1.mul_low(L1,6)-L2,6)/2]
    v=tuple(sorted((a,k,e)for (a,k),e in r.items()if e))
    out=[]
    for t,z,y in regs(v):
        if t+bval>0:continue
        for m in range(pole+2):
            w=sum((terms[h]*y[m-h]for h in range(m+1)),P())
            if w:out.append((pole-m,bval+t,z,w))
    return tuple(out)
def serial(T):
    return [[c,p,h,str(sy.expand(v))]for (c,p,h),v in sorted(T.items())if sy.expand(v)]
def write(u,kind,rows):
    path=results/f'v20backneg_{kind}deep{u}.json'
    orig=json.loads((results/f'v20backneg_{kind}{u}.json').read_text(encoding='utf8'))
    check={(c,b,h):sy.sympify(w)for c,b,h,w in orig['rows']}
    assert check=={(c,b,h):sy.sympify(w)for c,b,h,w in rows if b<0 and h>=0}
    ans=dict(u=u,scope='Rows [color,b,h,value], h=-1,0,1 denotes q^(-h).',prior_matches=True,rows=rows)
    path.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print(kind,u,len(rows),usage(),flush=True)
def gp(u):
    A=defaultdict(Q)
    for tag,c,nu,l,x,p in data(u,deep=True):
        g=gamma_args(u,tag,nu,l,x)
        if g is None:continue
        for h,t,k,w in regular(g,3 if u==3 else 2):
            if u==3 and h:continue
            for i,y in enumerate(w.mul_low(p,1-t).coeffs()):
                if y:A[c,i+t,h,k]+=y
    S=defaultdict(lambda:sy.S.Zero)
    for (c,p,h,k),q in A.items():
        if q:S[c,p,h]+=sy.Rational(str(q))*ZETA[k]
    write(u,'beta',serial(S))
@cache
def base(kind,a,c,d,v,l):
    g,t=pref(kind,a,c,d,v,l)
    terms=[]
    for slot,r,s,h in t:
        i=next(k for k,x in enumerate(h.v.coeffs())if x)
        if i>4:assert not h.u.truncate(i-4)
        u=h.u.left_shift(4-i)if i<=4 else h.u.right_shift(i-4)
        terms.append((slot,r,s,frac(u,h.v.right_shift(i),8)))
    return g,terms
def box(u):
    out=defaultdict(P)
    for tag,c,nu,l,h,p in data(u,deep=True):
        if not take(u,tag):continue
        k,g,kind,powers,rates,T=convert(u,tag,nu,l,h)
        n,S,F=tag
        if S[0]>0 and not kind:nu=nu[::-1]
        a,j,d,*V=[i+1 for i in nu]
        _,terms=base(kind,a,j,d,sum(V),l)
        p=p*k
        for slot,r,s,v0 in terms:
            w=(powers[0]+r,powers[1]+s)
            out[c,kind,slot,w,rates,g]+=v0.mul_low(p,8)
    left=defaultdict(lambda:sy.S.Zero)
    for (c,kind,slot,powers,rates,g),p in out.items():
        if not p:continue
        for i,x in enumerate(p.coeffs()):
            if not x:continue
            for j in range(8-i):
                if j>6:
                    assert not i
                    raise ValueError('need weight seven')
                if not reg(g)[j]:continue
                left[c,kind,slot,powers,rates,i+j-6]+=sy.Rational(str(x))*reg(g)[j]
    ans=defaultdict(lambda:sy.S.Zero)
    for (c,kind,slot,powers,rates,i),p in left.items():
        if not p:continue
        for (q,b0),t in expanded(kind,slot,powers,rates,max(4,-i)).items():
            if i+b0<=0:ans[c,i+b0,-q]+=p*t
    write(u,'box',serial(ans))
if __name__=='__main__':
    for u in (list(map(int,sys.argv[1:]))or(3,2,1)):
        gp(u)
        if u<3:box(u)

