"""All transverse shapes after exact v and azimuth integration; comparison with original integral."""
from v7twice import *
from flint import arb,ctx
def limits(shape,g):
    z,S,r,q,h=shape;T=z*S/(1-z+z*S)
    i,j=list(combinations(range(3),2))[g];k=3-i-j
    a,b,c=[mp.sqrt(real(r[w]*q[w]/T)) for w in (i,j,k)]
    d=mp.sqrt(real((1-T)/T))
    t0=max((a-b)**2,(d-c)**2);t1=min((a+b)**2,(d+c)**2)
    h0=(r[i]+r[j])*(q[i]+q[j])/T
    assert t0<t1
    return t0,t1,h0
def ab(q):
    return arb(int(q.p))/int(q.q)
def proof(shape):
    ctx.prec=180
    z,S,r,q,h=shape
    T=z*S/(1-z+z*S);L=1-S
    A=Fibre((0,1),*shape)
    order=list(combinations(range(3),2));intervals=[]
    def put(x,tag):intervals.append((x,tag))
    for f in {(tuple(y.coeffs())) for mask,p in A.masslist.items() if (mask>>2).bit_count()!=2 for y,n in p.factor()[1]}:
        if len(f)==2:put(-ab(f[0])/ab(f[1]),str(f))
        else:
            c,b,a=map(ab,f)
            for i in (1,-1):put((-b+i*(b*b-4*a*c).sqrt())/(2*a),str(f)+str(i))
    for g,(i,j) in enumerate(order):
        a,b,c=[ab(r[w]*q[w]/T).sqrt() for w in (i,j,3-i-j)]
        d=ab((1-T)/T).sqrt()
        t0=((a-b)**2).max((d-c)**2);t1=((a+b)**2).min((d+c)**2)
        hi=ab((r[i]+r[j])*(q[i]+q[j])/T)-t0
        lo=ab((r[i]+r[j])*(q[i]+q[j])/T)-t1
        assert hi>lo>0
        for m in (1,2,3):
            mask=m+(4<<i)+(4<<j)
            ps=[]
            for u in (lo,hi):
                a0=A.mass(mask)-A.H*S*h[g]
                a,b,c=(ab(a0[k])+ab(A.H[k]*S)*u for k in range(3))
                if m==1:
                    ps.append([-u*ab(S/(L*(r[i]+r[j])))])
                elif m==2:ps.append([-a/b])
                else:ps.append([(-b+v*(b*b-4*a*c).sqrt())/(2*c) for v in (-1,1)])
            for k,(w,t) in enumerate(zip(*ps)):
                put(w.union(t),str((m,g,k)))
    bad=[(l,r) for (i,l),(j,r) in combinations(intervals,2) if i.overlaps(j)]
    return len(intervals),bad
if __name__=='__main__' and len(sys.argv)==1:
    for d in (500,1000,2000,5000):
        print(d,proof(interior(1-Q(1,d))))
def radial(shape,g,n):
    t0,t1,h0=limits(shape,g)
    ns,ws=mp.gauss_quadrature(n,'legendre')
    low=mp.sqrt(t0);high=mp.sqrt(t1)
    for x,w in zip(ns,ws):
        t=((high+low+(high-low)*x)/2)**2
        h=Q(int(mp.nint((real(h0)-t)*10**27)),10**27)
        z,S,r,q,old=shape
        hs=[b*(1-h)/(1-old[g]) if k!=g else h for k,b in enumerate(old)]
        yield w/2,(z,S,r,q,hs)
def compressed(shape,blocks,pair,n):
    # d=5, epsilon=-1/2. Normalized t integrations can use a different channel per residue.
    result=defaultdict(lambda:mp.zero);common=defaultdict(set)
    for g in range(3):
        for weight,pt in radial(shape,g,n):
            A,s,mid,w=make(pt,pair,g)
            for c,num,den in together(A,s,blocks,Q(-1,2)):
                table=separate(num,den,g,common[c])
                @lru_cache(None)
                def integral_v(f,j,k):
                    y=defaultdict(P)
                    addfrac(y,{0:U*v**k},A.H*(P(list(f))**j if j else one))
                    return fred(y,A.H,Q(0))
                result[g,c]+=weight*mp.fsum(affine_average(a,b,mid,w,Q(-1,2))*integral_v(*k) for k,(a,b) in table.items())
    return result
def direct(shape,blocks,pair,n,m,l):
    # Direct product quadrature, one common t axis. No v projection or h residues.
    import numpy as np
    def ld(x):return np.longdouble(mp.nstr(real(x),23))
    nodes,ws=mp.gauss_quadrature(l,'legendre')
    v0=np.array([ld(x) for x in nodes]);ws=np.array([ld(x) for x in ws])
    # Piecewise Gauss incl v=0,1 endpoint layers
    cut=np.array([0,.0001,.001,.01,.05,.2,.5,.8,.95,.99,.999,.9999,1],dtype=np.longdouble)
    v0=np.concatenate([a+(b-a)*(1+v0)/2 for a,b in zip(cut,cut[1:])])
    ws=np.concatenate([ws*(b-a)/2 for a,b in zip(cut,cut[1:])])
    v0=v0[None,:];w0=1-v0
    y=np.array([ld(mp.cospi(mp.mpf(2*i+1)/(2*m))) for i in range(m)])[:,None]
    result=defaultdict(np.longdouble)
    base=Fibre(pair,*shape);r=shape[2];q=shape[3]
    dct=defaultdict(lambda:defaultdict(lambda:None))
    for c,p,ext,num in blocks:
        k=dct[c];ext=tuple(ext)
        if k[ext] is None:k[ext]=p(Q(-1,2))*num
        else:k[ext]+=p(Q(-1,2))*num
    for weight,pt in radial(shape,1,n):
        A,s,mid,w=make(pt,pair,1)
        x0=ld(mid)+ld(mp.sqrt(real(w)))*y
        H=1-ld(A.z*A.L)*w0
        a=ld(A.L)*v0*H
        b=ld(A.L*(1-A.z*A.L))*w0
        c0=ld(A.z*A.L**2)*v0*w0
        rest=[k for k in range(5) if k not in pair]
        ed={pair:c0}
        for i,k in enumerate(rest):
            ed[tuple(sorted((pair[0],k)))]=a*ld(r[i])
            ed[tuple(sorted((pair[1],k)))]=b*ld(q[i])
        free=orbit(pt,1)[0]
        for j,k in enumerate(combinations(rest,2)):
            val=ld(pt[4][1]) if j==1 else x0 if j==free else 1-ld(pt[4][1])-x0
            ed[k]=ld(A.S)*val*H
        g=[ed[k] for k in A.edges]
        ma={m:sum(x for (i,j),x in ed.items() if m>>i&1 and m>>j&1) for m in range(32) if m.bit_count()>=2}
        @lru_cache(None)
        def mon(t):
            return prod(x**k for x,k in zip(g,t) if k)
        for c,parts in dct.items():
            tot=0
            for ext,p in parts.items():
                amp=sum(ld(k)*mon(tuple(map(int,t))) for t,k in p.terms())
                tot+=amp/prod(ma[u] for u in ext)
            result[c]+=ld(weight)*np.sum(ws*tot*(v0*w0)**3/H**2)/m
    return {c:mp.mpf(str(w)) for c,w in result.items()}
def run():
    mp.dps=64
    shape=interior();count,bad=proof(shape);assert not bad
    pair=(0,2);blocks=list(rrblocks('RRq'))
    obj={'eps':'-1/2','pair':pair,'shape':str(shape),'source':'RRq','separated_poles_including_ends':count}
    for n in (6,11):
        r=compressed(shape,blocks,pair,n)
        total={c:mp.fsum(r[j,c] for j in range(3)) for c in ('FFf','FAf')}
        obj['projected'+str(n)]={c:mp.nstr(x,32) for c,x in total.items()}
        obj['groups'+str(n)]={str(c):mp.nstr(x,32) for c,x in r.items()}
        print(n,obj['projected'+str(n)],flush=True)
    for n,m,l in ((6,10,16),(10,16,28)):
        a=direct(shape,blocks,pair,n,m,l)
        obj['tensor'+str((n,m,l))]={c:mp.nstr(x,19) for c,x in a.items()}
        print(n,m,l,a,flush=True)
    err=max(abs(a[c]-total[c])/(1+abs(total[c])) for c in a)
    print('residual',err,flush=True)
    obj['max_scaled_error']=mp.nstr(err,6)
    (root/'results/v7third.json').write_text(json.dumps(obj,indent=1)+'\n')
    assert err<mp.mpf('1e-9')
if __name__=='__main__' and len(sys.argv)>1:run()
