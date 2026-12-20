"""Mixed soft-collinear front face. All hard invariants and dimensional spin are formal."""
from v9face import *
T=fmpq_mpoly_ctx.get(('u','a','b','l','n','x','H','J','K','e'))
u,a,b,l,n,x,H,J,K,e=T.gens()
O=T.constant(0);I=T.constant(1)
X=x*(1-x);m=2-2*e
sm=(3,5,6,7,10,18)
# scale u order 1, a,b,l,n order 2. Linear u is the transverse invariant.
args=(x*a,b,x*H,x*J+u,(1-x)*a,l,n,(1-x)*H,(1-x)*J-u,K)
face=[p.subs({i:0 for i in range(5)}) for p in args]
def mass(f):return sum(w for (i,j),w in zip(edges,args) if f>>i&1 and f>>j&1)
def tr(p):
    return T.from_dict({z:w for z,w in p.terms() if z[0]+2*sum(z[1:5])<=2})
def reduce1(r,jet):
    for d in sorted(set(q for E in r for q in E),key=lambda w:len(mass(w))):
        temp=defaultdict(lambda:defaultdict(lambda:O))
        for E,N in r.items():
            if N:temp[tuple(q for q in E if q!=d)][E.count(d)]+=N
        r={}
        for E,A in temp.items():
            j=max(A);v=sum((q*mass(d)**(j-k) for k,q in A.items()),O)
            if jet:v=tr(v)
            if not v:continue
            while j and not v%mass(d):j-=1;v=v/mass(d)
            r[tuple(sorted(E+(d,)*j))]=v
    return r
def clear(r):
    M=Counter()
    for E in r:M|=Counter(E)
    return sum((p*prod(mass(q) for q in (M-Counter(E)).elements()) for E,p in r.items()),O),prod((mass(q)**j for q,j in M.items()),start=I)
def extract(raw):
    groups=defaultdict(lambda:defaultdict(lambda:O))
    for (col,j,E),p in raw.items():
        F=tuple(k for k in E if k in sm)
        if len(F)<3:continue
        z=p.compose(*(args if len(F)==4 else face))
        if len(F)==4:z=tr(z)
        if z:groups[col,F][tuple(k for k in E if k not in sm)]+=e**j*z
    log('groups',len(groups),sum(map(len,groups.values())))
    table=defaultdict(lambda:defaultdict(lambda:O))
    for (col,F),r in groups.items():
        if len(F)==3:
            for D,p in r.items():table[col][tuple(sorted(D+F))]+=p*H*m
            continue
        # use the common denominator BEFORE taking the first nonzero jet
        y,z=clear(r)
        y=tr(y)
        assert not any(k[0]+2*sum(k[1:5])<2 for k,w in y.terms())
        g0=y.subs({0:0})*H*m+y.derivative(0).derivative(0)*2*X*b*J*K
        # u^2 coefficient Delta. Shifts O(b) of s04 and s24 cancel by the zero first jet.
        z0=z.subs({i:0 for i in range(5)})
        M=Counter()
        for D in r:M|=Counter(D)
        L=list(F)
        for k in M.elements():
            q=mass(k).subs({i:0 for i in range(5)})
            if not g0%q:g0=g0/q
            else:L.append(k)
        table[col][tuple(sorted(L))]+=g0
    return table
def simplify(tab):
    out={}
    global args
    old=args
    # regular masses at the face, singular denominators kept at first order
    saved={q:mass(q) if q in sm else mass(q).subs({i:0 for i in range(5)}) for q in range(32) if q.bit_count()>=2}
    global_mass=globals()['mass']
    globals()['mass']=lambda q:saved[q]
    try:
        for c,r in tab.items():
            r=reduce1(r,False);log('join',c,len(r))
            num,den=clear(r);den*=H*m
            g=num.gcd(den)
            out[c]=num/g,den/g
            log(c,len(num),len(out[c][0]),len(out[c][1]),str(out[c][1])[:125])
    finally:globals()['mass']=global_mass
    return out
def predict():
    # hard legs parent P, 3,4. gluon momentum label g
    def top(q,p,r):return (1-e)*(2*q*(q+p+r)+(1-e)*(p*p+r*r)-2*e*p*r)
    def emitter(w):return [2*w,H*n+J*l+K*a-2*w]
    out=defaultdict(lambda:O)
    for gluon,(q,p,r,w) in enumerate(((K,H,J,K*a),(J,H,K,J*l),(H,J,K,H*n))):
        split=[('A',2*(1-X)**2),('f',2*X*(1-e-2*X))] if not gluon else [('F',2-(3+e)*X)]
        for sc,v in split:
            for c,W in zip(('F','A'),emitter(w)):
                name='F'+''.join(sorted((sc,c),key='FAf'.index))
                out[name]+=v*W*top(q,p,r)*q*(I if sc=='f' else (1-e))
    return out,6*(1-e)*H*J*K*a*l*n*X*b
def run():
    raw=data();out=simplify(extract(raw));model,d=predict();results={}
    for c in ('FFF','FFA','FAA','FFf','FAf','S'):
        y,w=out.get(c,(O,I))
        p=y*d;q=w*model[c]
        log(c,p==q,p.leading_coefficient()/q.leading_coefficient() if q else '-')
        results[c]=dict(equal=p==q,terms=len(y),den=str(w))
    assert all(q['equal'] for q in results.values())
    return results
if __name__=='__main__':
    (root/'results/v9mixed.json').write_text(json.dumps(run(),indent=1)+'\n')
