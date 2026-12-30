"""Open-angle Mellin-Legendre construction in physical dimension. No w, J, L,
angular bins or moment inversion. See derivations/v4direct.md for the ordered sum.
Nodes are interior. At fixed level this is a diagnostic, not a physical answer.
"""
import v4global as geo, v4certificate as chk, v4poles as pol, v4moments as mom
from v4loop import colors,unpack,load
from v4toric import *
from flint import arb,arb_series as A,ctx
import hashlib
import gzip,math
@lru_cache(None)
def images(n,ext,M):
    """Maps from new labels to old labels. If reverse, reverse alpha only."""
    E=list(combinations(range(n),2));ts=geo.masks_to_type(M) if M else ()
    flip=M and tuple((a^b).bit_count() for a,b in zip(M,M[1:]))!=ts
    ends=geo.canon_masks(ts)
    target=tuple(ends[-1]^x for x in reversed(ends)) if flip else ends
    best=None;V=[]
    for p in permutations(range(n)):
        def rel(m):
            if m<0:return -(1<<p.index((-m).bit_length()-1))
            return sum(1<<i for i,a in enumerate(p) if (m>>a)&1)
        if M and tuple(map(rel,M))!=target:continue
        d=tuple(sorted(map(rel,ext)))
        if best is None or d<best:best=d;V=[]
        if d==best:V.append((tuple(E.index(tuple(sorted((p[i],p[j])))) for i,j in E),p))
    assert V
    return ts,tuple(target) if M else (),best,tuple(V)
def archive():
    table=defaultdict(lambda:defaultdict(lambda:defaultdict(F)))
    for src in mom.sources:
        n=5 if src.startswith('RR') else 4
        def add(c,ext,M=()):
            ts,path,ds,im=images(n,tuple(sorted(ext)),tuple(M))
            g='RR' if n==5 else ('RV' if M else 'UV')
            sub=table[g,ts][c,ds,path]
            def put(w,e,E=()):
                if E:
                    u,v=min((tuple(e[j] for j in b),(E[0],)+tuple(E[1+i] for i in p)) for b,p in im)
                else:u,v=min(tuple(e[j] for j in b) for b,p in im),()
                for i,z in enumerate(w):
                    if z:sub[u,v,i]+=z
            return put
        if src in mom.files:
            obj=load(mom.files[src])
            scale=F(*obj.get('multiplier',[1,1]))
            for c,ext,M,rows in obj['rows']:
                if M[-1].bit_count()<2:continue
                put=add(c,ext,M)
                for t in rows:
                    q,d,e,E=unpack(t)
                    put([F(0)]*d+[q*scale],e,E)
            del obj
        else:
            for c,w,ext,P in mom.rrblocks(src):
                # D(e)=4-2e, substitute e=2-D/2.
                a=w(Poly([2,F(-1,2)])).coeffs()
                put=add(c,ext)
                for e,q in P.terms():put([q*v for v in a],list(map(int,e)))
        print(src, time.time(),flush=True)
    data={}
    for (g,t),groups in table.items():
        rows=[]
        for (c,d,m),q in groups.items():
            vals=[[list(e),list(E),i,int(w.p),int(w.q)] for (e,E,i),w in sorted(q.items()) if w]
            if vals:rows.append([c,d,m,vals])
        data[g+''.join(map(str,t))]=rows
    return data
def save():
    d=archive()
    with open(ROOT/'results/v4direct.gz','wb') as fp,gzip.GzipFile(fileobj=fp,mode='wb',filename='',mtime=0) as f:
        f.write(json.dumps(d,separators=(',',':')).encode())
    print({k:(len(v),sum(len(x[-1]) for x in v)) for k,v in d.items()})
def read():
    with gzip.open(ROOT/'results/v4direct.gz','rt') as f:return json.load(f)
if __name__=='__main__' and 'prepare' in sys.argv:save()
def verify(dat,J=2,L=2,h=F(13,9)):
    # Independent global check after undoing the projective-coordinate choice.
    import v4loop as lp,v4analytic as joint,cdr_project5 as rr
    D=2+2*h
    report={}
    for g in ('UV','RV','RR'):
        polys=defaultdict(lambda:lp.ctx(5 if g=='RR' else 4).constant(0))
        n=5 if g=='RR' else 4
        c=lp.ctx(n)
        @lru_cache(None)
        def shift(m):
            u=sum((s for s,e in zip(c.gens(),combinations(range(n),2)) if
                ((m>=0 and all((m>>j)&1 for j in e)) or (m<0 and (-m).bit_length()-1 in e))),c.constant(0))
            if m==2**n-1:return c.constant(1)
            return sum((1-u)**i for i in range(J))
        for group,arr in dat.items():
            if not group.startswith(g):continue
            by={}
            for col,d,m,ts in arr:
                m=tuple(m)
                if m and m not in by:by[m]=lp.Sector(m,D,L)
                q=defaultdict(lambda:defaultdict(F))
                for e,b,i,u,v in ts:q[tuple(b)][tuple(e)]+=F(u,v)*D**i
                p=sum((c.from_dict(dict(r))*(by[m].moment(b) if m else 1) for b,r in q.items()),c.constant(0))
                polys[col]+=p*prod(shift(k) for k in d)
        test=joint.fresh(g,J,L,h)
        op=lp.Projection(D,n)
        assert set(k for k,p in polys.items() if p)==set(k for k,p in test.items() if any(p.values()))
        for col,p in polys.items():
            r=op.sum(lp.fold(p)) if n==4 else op.transform(op.reduce(rr.sym(p),0,1)*10)
            assert {k:v for k,v in r.items() if v}=={k:v for k,v in test[col].items() if v},(g,col)
        report[g]={k:len(v) for k,v in test.items()}
        print('verify',g,report[g],flush=True)
    return dict(h=str(h),J=J,L=L,exact_matches=report)
if __name__=='__main__' and 'verify' in sys.argv:
    (ROOT/'results/v4directcheck.json').write_text(json.dumps(verify(read()),indent=1)+'\n')
def line(a,b,N):
    """List of (node, weight) in (0,1). Weight includes eps if a<=0."""
    x=A([a,b]);e=A([0,1])
    assert a>0 or b
    m=1/x if a else A([F(1,b)])
    ms=[m*e if a<0 else m]
    for j in range(1,N):
        m=m*(x-j)
        if a+j==0:m/=b
        else:m/=x+j
        ms.append(m*e if a+j<0 else m)
    for j in range(N):
        z,w=arb.legendre_p_root(N,j,weight=True)
        s=ms[0]
        u,v=arb(1),z
        for k in range(1,N):
            s+=ms[k]*((2*k+1)*v)
            u,v=v,((2*k+1)*z*v-k*u)/(k+1)
        yield (1+z)/2,s*w/2
def sparse(A0,B,level):
    """Smolyak difference sum with |multi-level|<=level. Expand telescoping."""
    d=len(B)
    @lru_cache(None)
    def nodes(j,t):
        return tuple(line(A0[j],B[j],2**t))
    def partitions(i,n):
        if i==d-1:
            yield (n,);return
        for k in range(n+1):
            for p in partitions(i+1,n-k):yield (k,)+p
    for k in range(min(level,d-1)+1):
        f=(-1)**k*math.comb(d-1,k)
        for t in partitions(0,level-k):
            for a in product(*(nodes(j,v) for j,v in enumerate(t))):
                yield [x for x,w in a],prod(w for x,w in a)*f
def legtest():
    e=A([0,1]);count=0
    for a,b in [(-12,-16),(-4,-2),(0,-1),(1,0),(3,-2)]:
        N=19
        vals=list(line(a,b,N))
        for i in range(N):
            got=sum(w*z**i for z,w in vals)
            ref=A([F(1,b)]) if a+i==0 else (e if a<=0 else A([1]))/A([a+i,b])
            for j in range(ctx.cap):assert ref[j].overlaps(got[j]) and got[j].is_finite()
            count+=1
    return count
def power(x,a):
    return (a*x.log()).exp()
def push(s,z,i,j):
    """Normalized pair delta by a C-infinity flat step, t in (1/16,15/16)."""
    n=3 if len(s)==3 else (4 if len(s)==6 else 5)
    x=[sum(v for p,v in s.items() if k in p) for k in range(n)]
    t=s[i,j]/(x[i]*x[j])
    y=(16*t-1)/14
    if y<=0 or y>=1:return
    if not (0<y<1):raise ArithmeticError('increase precision at bump edge')
    k=(1/y-1/(1-y)).exp()
    psi=16*k/((1+k)**2*14)*(1/y**2+1/(1-y)**2)
    r=(z*(1-t)/(t*(1-z))).sqrt()
    def cosine(k,l):
        return arb(1) if k==l else 1-2*s[min(k,l),max(k,l)]/(x[k]*x[l])
    p=[(cosine(k,i)+cosine(k,j))/(2*(1-t).sqrt()) for k in range(n)]
    q=[(cosine(k,i)-cosine(k,j))/(2*t.sqrt()) for k in range(n)]
    def c(k,l):return cosine(k,l)+(1/r-1)*p[k]*p[l]+(r-1)*q[k]*q[l]
    d=[c(a,a).sqrt() for a in range(n)]
    H=sum(a*b for a,b in zip(d,x))/2
    sp={(a,b):x[a]*x[b]*(d[a]*d[b]-c(a,b))/(2*H**2) for a,b in s}
    assert all(v>0 for v in sp.values()) and sum(sp.values()).contains(1)
    assert (sp[i,j]*H**2/(x[i]*x[j]*d[i]*d[j])).overlaps(z)
    h=A([1,-1])
    jac=power(H,1-2*(n-1)*h)/prod(d[a] for a in range(n) if a not in (i,j))
    return sp,jac*psi*t*(1-t)/(z*(1-z))*(x[i]*x[j]*d[i]*d[j]/(2*H**2))
def tensor(rows,t,alpha,s):
    """Numerical jets of all columns at unregulated arguments. Gamma(eps) stripped."""
    e=A([0,1]);D=4-2*e
    vals=tuple(s[ab] for ab in sorted(s));n=4 if len(s)==6 else 5
    @lru_cache(None)
    def mass(m):
        return sum(v for ab,v in s.items() if ((m>0 and all((m>>i)&1 for i in ab)) or
                     (m<0 and (-m).bit_length()-1 in ab)))
    @lru_cache(None)
    def shift(M):
        a=alpha if M==geo.canon_masks(t) else alpha[::-1]
        f=sum(a[i]*a[j]*mass(M[i]^M[j]) for i,j in combinations(range(len(M)),2))
        u=sum(y*mass(k) for y,k in zip(a,M))-f
        v=tuple(-sum(y*w for ab,w in s.items() if i in ab for y,k in zip(a,M) if k>>(sum(ab)-i)&1) for i in range(n))
        return f,(u,)+v
    @lru_cache(None)
    def loop(M,E,k):
        if not M:return A([1])
        f,w=shift(M);m=len(M)-2-k
        q=prod(e+j for j in range(m)) if m>=0 else 1/(e-1)
        assert m>=-1
        out=power(f,-m-e)*q*prod(u**j for u,j in zip(w,E) if j)
        a,*b=E
        if a:out+=loop(M,(a-1,*b),k+1)*a*(a-1+D/2+sum(b))/(k+1)
        for (i,j),r in s.items():
            if b[i] and b[j]:
                B=b.copy();B[i]-=1;B[j]-=1
                out+=loop(M,(a,*B),k+1)*r*b[i]*b[j]/(k+1)
        return out
    @lru_cache(None)
    def mon(x):return prod((u**a for u,a in zip(vals,x) if a),start=arb(1))
    out=defaultdict(lambda:A([0]))
    for c,d,M,ts in rows:
        acc=defaultdict(arb)
        for x,E,j,u,v in ts:acc[tuple(E),j]+=mon(tuple(x))*u/v
        den=prod(mass(a) for a in d)
        out[c]+=sum(a*D**j*loop(tuple(M),E,0) for (E,j),a in acc.items())/den
    return out
def common(n,g):
    e=A([0,1]);h=1-e;r=n-2
    base=prod(2*(h-F(j,2)).rgamma() for j in range(r))*arb.pi()**F(-r*(r-1),4)
    base*=(r*arb.const_euler()*e).exp()/h
    if g=='RV':base*=(e*arb.const_euler()).exp()*(1+e).gamma()*e.cos_pi()
    return base
@lru_cache(None)
def rotation(n,order):
    d,x,s,w=chart(n,order)
    return {k:[(tuple(map(int,m)),int(c)) for m,c in v.terms()] for k,v in s.items()},[[(tuple(map(int,m)),int(c)) for m,c in p.terms()] for p,a,b in w[-(n-2):]]
def evaluate(p,x):
    return sum(c*prod((u**b for u,b in zip(x,e) if b),start=arb(1)) for e,c in p)
def data_for(arc):
    pp=defaultdict(set)
    for g,rows in arc.items():
        tag=tuple(map(int,g[2:])) if g[:2]=='RV' else g
        for c,d,M,ts in rows:pp[tag].add(tuple(d))
    pol.patt=pp
    pol.bound.cache_clear()
gain_table={}
cap_gain=True
def use_faces(active=True,cap=True):
    global gain_table,cap_gain
    cap_gain=cap
    if not active:
        gain_table={}
        return
    with gzip.open(ROOT/'results/v4prune.gz','rt') as fp:data=json.load(fp)
    assert hashlib.sha256((ROOT/'results/v4direct.gz').read_bytes()).hexdigest()==data['sha256']
    gain_table={k:{tuple(ray):v for ray,v in q} for k,q in data['gain'].items()}
    return data['simultaneous']
def abc(name,R,steps):
    import numpy as np
    V=np.array(R,dtype='int64')
    a=pol.intercept(name,V,[1+len(q) for j,q in steps])
    if gain_table:
        extra=np.array([gain_table[name].get(row,0) for row in R],dtype='int64')
        if cap_gain:extra=np.minimum(extra,np.maximum(0,1-a-chk.slope(name,V)))
        a+=extra
    b=chk.slope(name,V)
    z=sum(len(q) for j,q in steps)
    assert np.all((b>0)|(a>0))
    return tuple(map(int,a+b))+(1,)*z,tuple(map(int,-b))+(0,)*z
def point(name,R,det,order,steps,aa,bb,U,z,rows):
    """Smooth all-pair numerator over a common monomial. Never set h=1 before projection."""
    n,hh,t,j=chk.parse(name);r=n-2
    x=[prod(v**k for v,k in zip(U,a) if k) for a in zip(*R)]
    v=[a**2 for a in x[:r]]
    u=iter(U[len(R):]);g=[None]*(r*(r+1)//2);rad=arb(1);jac=arb(det*2**(r+len(t)))
    for (i,drop),a in zip(steps,x[r:]):
        rad*=a;g[i]=rad;jac*=rad**(1+len(drop))
        for k in drop:
            y=next(u);g[k]=rad*y;jac*=y
    assert all(g)
    b=[a**2 for a in x[r+len(steps):]];b.insert(j,arb(1))
    W=sum(b);alpha=[a/W for a in b];jac*=prod(b)/W**len(b)
    ss,dd=rotation(n,order)
    raw={k:evaluate(p,v+g) for k,p in ss.items()};S=sum(raw.values())
    s={k:y/S for k,y in raw.items()}
    h=A([1,-1]);e=1-h
    jac=jac*power(prod(v)**2/S**n,h)
    for a,c in enumerate(dd):jac*=power(evaluate(c,v+g),2*h-1-a)
    for u,a,b in zip(U,aa,bb):jac/=power(u,a+b*e)
    out=defaultdict(lambda:A([0]))
    for pair in s:
        moved=push(s,z,*pair)
        if moved is None:continue
        sp,w=moved
        for c,y in tensor(rows,t,alpha,sp).items():out[c]+=jac*w*y
    return out
def cubes(arc,steps_only=False):
    """Lazy stream. Depends on the integer fan built by bash src/v4fan.sh."""
    data_for(arc)
    rotations=defaultdict(list)
    for n in (4,5):
        for o,q,hh in geo.angles(n):rotations[n,hh].append((o,q))
    for i in range(6):
        with open(ROOT/f'build/v4cells{i}') as f:
            for line0 in f:
                name,det,*y=line0.split()
                n,h,t,j=chk.parse(name);key=chk.group(name)+''.join(map(str,t))
                d=n-2+max(h)+len(t)
                a=tuple(map(int,y));R=tuple(a[k:k+d] for k in range(0,len(a),d))
                for o,q in rotations[n,h]:
                    yield key,name,R,int(det),o,q
                    if steps_only:break
def evaluate_cube(arc,cube,z,level):
    key,name,R,det,o,q=cube
    g=chk.group(name);n=chk.parse(name)[0]
    aa,bb=abc(name,R,q)
    k=sum(a<=0 for a in aa)+int(g!='RR')
    assert ctx.cap>k
    tot=defaultdict(lambda:A([0]))
    for U,w in sparse(aa,bb,level):
        for c,val in point(name,R,det,o,q,aa,bb,U,z,arc[key]).items():tot[c]+=val*w
    norm=common(n,g)
    return k,{c:norm*v for c,v in tot.items()}
def compute(z,level,arc,select=lambda x:True):
    """Return each selected cube separately. Powers -k,...,0, including spurious poles.
    select restricts the sum. No claim about the tail is made for any finite level."""
    z=arb(z);assert 0<z<1
    for cube in cubes(arc):
        if select(cube):
            k,v=evaluate_cube(arc,cube,z,level)
            yield cube,{c:{j-k:p[j] for j in range(k+1)} for c,p in v.items()}
def demo():
    ctx.prec=224;ctx.cap=12
    checks=legtest()
    arc=read();t0=time.time()
    tab={}
    for cube in cubes(arc,True):
        g,name,R,det,o,q=cube
        if g in tab:continue
        aa,bb=abc(name,R,q)
        k,v=evaluate_cube(arc,cube,arb('0.5'),0)
        if not v or all(x[0].is_zero() and x[k].is_zero() for x in v.values()):continue
        assert all(x[j].is_finite() for x in v.values() for j in range(k+1))
        tab[g]=dict(cube=cube,A=aa,B=bb,powers=list(range(-k,1)),node={c:[x[j].str(14) for j in range(k+1)] for c,x in v.items()})
        print(g,name,k,list(v),time.time()-t0,flush=True)
        if len(tab)==len(arc):break
    assert set(tab)==set(arc)
    out=dict(note='One nonzero level-zero cell per topology. No regulator. Individual entries depend on chosen partition and quadrature. NOT a physical angle result.',z='1/2',bits=224,poly_tests=checks,table=tab)
    (ROOT/'results/v4directnode.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__' and 'demo' in sys.argv:demo()
def beta_lines(a,b,N):
    """Return Beta(a,b) times eps for each endpoint at a nonpositive integer."""
    x,y=int(a[0].unique_fmpz()),int(b[0].unique_fmpz())
    e=A([0,1])
    def half(p,q):
        return power(arb('0.5'),p)*sum(w*power(1-z/2,q-1) for z,w in line(int(p[0].unique_fmpz()),int(p[1].unique_fmpz()),N))
    return half(a,b)*(e if y<=0 else 1)+half(b,a)*(e if x<=0 else 1)
def stress(N):
    # Three independent beta variables, only the second has a polar face.
    e=A([0,1]);h=1-e
    y=h*beta_lines(h+1,h,N)*beta_lines(2*h+2,3*h-3,N)*beta_lines(2*h-1,2*h+2,N)*(h+1)/(2*(2*h+1))
    return [abs(y[0]+F(1,72)),abs(y[1]+F(17,108))]
def angletest(z0,N):
    # Three hard legs in the preimage. t, x1 and x2 are unshifted.
    from ibp_poles import basis
    z=arb(z0);e=A([0,1]);h=1-e;tot=A([0]);logs=[arb(0),arb(0)]
    grid=[((1+u)/2,w/2) for u,w in (arb.legendre_p_root(N,j,weight=True) for j in range(N))]
    for y,wy in grid:
        t=(1+14*y)/16
        for v,wv in grid:
            for x in (v**5/2,1-v**5/2):
                d=1-t*x;u=(1-x)/d
                s={(0,1):t*x*u,(0,2):(1-t)*x/d,(1,2):1-x}
                p,jac=push(s,z,0,1)
                wt=power(prod(s.values()),-e)*jac*(wy*wv*14/16*5*v**4/2*x*u/d)
                a,b,c=p.values()
                for U,V,W,f in [(b,c,a,1),(a,c,b,2)]:
                    val=wt*(h*(U/V+V/U)+2*W/(U*V)-2*e)*f
                    tot+=val
                    logs[0]+=val[0]*W.log()
                    logs[1]+=val[0]*(U*V/W).log()
    with mp.workdps(58):
        ref=basis(z0);ans=[tot[0],tot[1],*logs]
        return [float(abs(v-arb(str(y)))/(1+abs(arb(str(y))))) for v,y in zip(ans,ref)]
def bench():
    from v4continue import unmask,bounds
    ctx.prec=1024;ctx.cap=12
    e=A([0,1]);amp={}
    for g in ('RR','RV','UV'):
        p=1/unmask(g,e)
        amp[g]=[float(abs(p[i]).log()/arb(10).log()) for i in range(int(bounds(g)[F(1)])+1+int(g!='RR'))]
    ctx.prec=350;ctx.cap=3
    st={}
    for n in (4,8,16,32,64,96):
        a=stress(n);print(n,a[0].str(6),a[1].str(6),flush=True)
        st[n]=[x.str(14) for x in a]
    ctx.cap=2
    v={}
    for z in ('0.5','0.1','0.9'):
        v[z]={}
        for n in (32,64,96,128):
            err=angletest(z,n)
            print(z,n,err,flush=True);v[z][n]=err
    obj=dict(note='Stripped inverse-mask log10 magnitudes. Direct moment absolute differences from independent constants. Angular errors scaled by (1+abs(ref)), order A,A1,W,H. No full-color precision claim.',log10_inverse=amp,moment=st,flow=v)
    (ROOT/'results/v4directbench.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__' and 'bench' in sys.argv:bench()
def uvjob(args):
    cube,j=args
    k,v=evaluate_cube(uvdata,cube,arb('0.5'),j)
    return {c:[x[t].str(38) for t in range(k+1)] for c,x in v.items()}
def profile(level=1):
    import multiprocessing
    global uvdata
    ctx.prec=192;ctx.cap=7
    uvdata={'UV':read()['UV']}
    use_faces('faces' in sys.argv,'raw' not in sys.argv)
    cells=[x for x in cubes(uvdata) if x[0]=='UV']
    assert len(cells)==1036
    dl=dict(faces=bool(gain_table),cap=cap_gain,note='All UV cells and pairs, direct angular transport. Inadequate levels for physics. Powers of epsilon below -3 are spurious. Reference from independently subtracted four-body cut.',z='0.5',cells=len(cells),powers=list(range(-6,1)),levels={},ref=load('v4b_uv.json')['points']['.5']['UV'])
    with multiprocessing.get_context('fork').Pool(6) as pool:
        for j in range(level+1):
            acc=defaultdict(lambda:[arb(0) for _ in range(7)])
            for i,val in enumerate(pool.imap(uvjob,((cube,j) for cube in cells),chunksize=4)):
                for c,row in val.items():
                    for k,x in enumerate(row):acc[c][7-len(row)+k]+=arb(x)
                if i%200==0:print(j,i,time.time(),flush=True)
            out={c:[x.str(14) for x in row] for c,row in acc.items()}
            dl['levels'][j]=out
            print(j,'FAA',out['FAA'],flush=True)
            (ROOT/('results/v4directuvcap.json' if gain_table and cap_gain else ('results/v4directuvfaces.json' if gain_table else 'results/v4directuv.json'))).write_text(json.dumps(dl,indent=1)+'\n')
if __name__=='__main__' and 'uv' in sys.argv:profile(int(sys.argv[-1]))
