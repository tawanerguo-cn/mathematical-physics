"""Hard-t residue through the finite coefficient, with the full three-mass period."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_join import *
from v20backr1t_hpl import endpoint,shuffle,kseries
@cache
def masterK(A,B):
    out=[sp.S.Zero]*5
    for k in range(1,5):
        for n in range(1,k+1):
            for i in range(k-n+1):
                j=k-n-i
                for (w,_),c in kseries(n).items():
                    for u,v in shuffle(w,(0,)*i):
                        for t,z in shuffle(u,(1,)*j):
                            out[k]+=A**i*B**j*c*v*z*endpoint((0,)+t)
    assert sp.expand(out[1]-sp.zeta(2))==0
    assert sp.expand(out[2]+(3+A+2*B)*sp.zeta(3))==0
    return [sp.expand(sum(out[j]*reg(common)[k-j]for j in range(k+1)))for k in range(5)]
def tv(data,h,reverse=False):
    nodes,uv=data
    T={};D={}
    for key,p,rows in nodes:
        c,xi,yi,soft,idx,sy,sd,pair,q=key
        X=(1+(xi>=2))*h
        A=(1+(yi>=2))*h+sy;B=(2-(yi>=2))*h+sd
        outside=norm()[0]*fac(pair,3*h-X,q)/(X+soft)
        for (unused,v),P0 in rows.items():
            assert unused==0
            i=p[1]+v;j=p[3]
            if idx:m,n=bridge(i,j,A,B)
            else:m,n=betaR(i,j,A,B),R(0)
            if m:addto(D,(c,combine(common,betaG(A,B)),0),P0*poly(m*outside,-1,6))
            if n:
                assert n.val()>=0
                addto(D,(c,(A,B),1),P0*poly(n*outside,0,6))
            if xi%2==int(reverse):
                u,w=corner(i,j,A,B,idx)
                if u:addto(D,(c,common,0),-P0*poly(u*outside,-1,6))
                if w:addto(D,(c,combine(common,dg),0),-P0*poly(w*outside,-1,6))
    for (c,G,m),W in D.items():
        if not m:record(T,c,W,LO-2,G,1)
        else:
            A,B=G
            for j,q in enumerate(W.coeffs()):
                if not q:continue
                r=j+LO-1
                assert r>=-3
                v=sp.Rational(int(q.p),int(q.q))
                for k in range(1,2-r):addto(T,(c,r+k),v*masterK(A,B)[k])
    return simplify(T)
def calculate():
    B=[(c,k,p,byxy(V))for c,k,p,V in readbeta()]
    T=tridata()
    tm=time.monotonic()
    samples={}
    for h in range(2,14):
        t=tv(T,h);u=tv(T,h,True)
        assert t==u,(h,simplify({k:t.get(k,0)-u.get(k,0)for k in set(t)|set(u)}))
        for k,v in beta_value(B,h,1).items():addto(t,k,v)
        samples[h]=simplify(t)
        print('endpoints',h,round(time.monotonic()-tm,3),usage(),flush=True)
    writeout(samples,'samples')
    return samples
def finish(samples):
    inner=readout('interior')[0]
    total=rational_samples(samples)
    for (c,r),q in inner.items():addto(total,(c,r-1,-1),q)
    total=simplify(total)
    prev=json.loads((results/'v20backr1t.json').read_text(encoding='utf8'))
    assert pack({k:v for k,v in total.items()if k[1]<=-2})==prev['terms']
    check=results/'v20backm1rv_hardXY.json'
    if check.is_file():
        ref=json.loads(check.read_text(encoding='utf8'))
        for j,key in ((-3,'xy'),(-2,'xt')):
            rows=ref['pieces'][key];last=max(row[1]for row in rows)
            a={(c,r):sp.sympify(q)for c,r,p,q in rows if p==j}
            b0={(c,r):v for (c,r,p),v in total.items()if p==j and r<=last}
            delta=simplify({k:a.get(k,0)-b0.get(k,0)for k in set(a)|set(b0)})
            print('overlap',key,len(b0),last,delta,flush=True)
            assert not delta
    prev.update(terms=pack(total),b_bounds=[-5,0],samples=sorted(samples))
    (results/'v20backr1t_full.json').write_text(json.dumps(prev,indent=1),encoding='utf8')
    print(pack({k:v for k,v in total.items()if k[1]>-2}),flush=True)
if __name__=='__main__':finish(calculate() if len(sys.argv)==1 else readout('samples'))
