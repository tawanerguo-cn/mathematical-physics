"""Independent rational recurrence for the free axis W and its convergent MZV master."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1single_eval import *
from v20backr1t_eval import betaR,betaG,common,poly,byxy
from v20rvjet_rat import R,b
from v20mzv import hpl
from itertools import product
from math import prod
@cache
def bridge(i,j,A,B):
    # I_{i,j} = m*Gamma(1+Ab)Gamma(1+Bb)/Gamma(1+(A+B)b)+n*I_{-1,0}
    m=R();n=R()
    def inc(t,s,q=1):
        nonlocal m,n
        u,v=bridge(t,s,A,B);m+=q*u;n+=q*v
    if i<0 and j<0:
        inc(i+1,j);inc(i,j+1)
    elif j>0:
        inc(i,j-1);inc(i+1,j-1,-1)
    elif i>0 and j<0:
        inc(i-1,j);inc(i-1,j+1,-1)
    elif j<0:
        h=1/(j+1+(B+1)*b)
        inc(i,j+1,h*(j+2+(A+B)*b))
        m+=b*h*betaR(1,j,A,B)
    elif i<-1:
        h=1/(i+1+(A-1)*b)
        inc(i+1,0,h*(i+2+(A+B)*b))
        m-=b*h*betaR(i+1,0,A,B)
    elif i==-1:n=R(1)
    else:
        h=1/(i+1+(A+B)*b)
        inc(i-1,0,h*(i+(A-1)*b))
        m+=b*h*betaR(i,0,A,B)
    assert m.val()>=-1 and n.val()>=0,(i,j,A,B,m,n)
    return m,n
@cache
def master(A,B,order):
    g=hpl(max(2,order+1))
    out=[sy.S.Zero]
    for h in range(1,order+1):
        s=sy.S.Zero
        for w in product((0,1),repeat=h):
            a=1;t=0
            for k in reversed(w):
                if k:a,t=B*a,(B+1)*t-a
                else:a,t=A*a,(A-1)*t
            if t:s+=t*g((0,*w))
        out.append(sy.expand(s))
    return out
def data():
    low=0;blocks=[]
    for c,s,T in items():
        k=min(r for p in T.values()for r in p)
        low=min(k,low)
        block=[]
        for (x,y),row in T.items():
            seq=[Q(0)]*(4-k)
            for h,v in row.items():seq[h-k]=Q(str(v))
            block.append((x,y,P(seq)))
        blocks.append((c,s,k,block))
    return low,blocks
def moment_eval(h,blocks):
    ans=defaultdict(lambda:sy.S.Zero)
    for c,s,k,block in blocks:
        A,B=((h,1+2*h)if s!=2 else(1+2*h,h))
        Y,D=1+h,2*h
        G0=combine(common,betaG(Y,D));G1=combine(G0,betaG(A,B))
        r0,r1=P([]),P([])
        for x,y,w in block:
            if s==2:x=x[::-1]
            m,n=bridge(*x,A,B)if s>=0 else(betaR(*x,A,B),R(0))
            d=poly(betaR(*y,Y,D),-1,2-k)
            e=d*w
            r0+=e*poly(m,-1,2-k)
            if n:r1+=e*poly(n,0,2-k)
        pref=poly(norm()[0],0,3-k)
        for ismaster,v,lo in [(0,pref*r0,k-2),(1,pref*r1,k-1)]:
            if not v:continue
            a=reg(G0 if ismaster else G1)
            if ismaster:
                z=master(A,B,1-lo)
                a=[sy.expand(sum(a[j]*z[l-j]for j in range(l+1)))for l in range(2-lo)]
            for j,r in enumerate(v.coeffs()):
                if not r or j+lo>1:continue
                q=sy.Rational(str(r))
                for l in range(2-lo-j):
                    if a[l]:ans[c,j+lo+l]+=q*a[l]
    return trim(ans)
def denom(x):return x*x*(2*x+1)*(x+1)**2
def interp(values,low):
    nodes=sorted(values)
    ans={}
    x=sy.Symbol('x');q=sy.Symbol('q')
    for c,r in sorted(set(k for V in values.values()for k in V)):
        n=max(1,5+r-low+1)
        assert n<len(nodes)
        v=sy.S.Zero
        for j in nodes[:n]:
            a=values[j].get((c,r),0)
            if a:
                v+=a*denom(j)*prod((x-k)/(j-k)for k in nodes[:n]if j!=k)
        v=sy.expand(v)
        for j in nodes[n:]:
            assert not sy.expand(v.subs(x,j)-denom(j)*values[j].get((c,r),0)),(c,r,j)
        # [q^0..q^2] 1/((q-1)^2(2q-1))= -1-4q-11q^2.
        z=sy.expand(v.subs(x,q-1)*(-1-4*q-11*q*q))
        for k in range(3):ans[c,r-1,k-3]=z.coeff(q,k)
    return trim(ans)
def go():
    low,blocks=data();V={};t0=time.monotonic()
    for h in range(2,11-low):
        V[h]=moment_eval(h,blocks)
        print('chi',h,'terms',len(V[h]),'seconds',round(time.monotonic()-t0,2),usage(),flush=True)
    terms=interp(V,low)
    bad=check(terms)
    target=results/'v20backr1single_bridge.json'
    target.write_text(json.dumps(dict(low=low,chi=list(V),samples={h:output(v)for h,v in V.items()},terms=output(terms),mismatch=output(bad)),indent=1)+'\n',encoding='utf8')
    assert not bad
if __name__=='__main__':go()
