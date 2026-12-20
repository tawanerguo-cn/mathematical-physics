"""All-epsilon s134 projection. Half-interval Frobenius series fix two Mellin
boundary values. The z expansion then uses triangular first-order recurrences.
"""
from v4r_eval import ROOT,acb,arb,acb_poly,ctx,json,time,pref,B,lru_cache
from math import comb
def moments(h,N):
    # The unit argument of every Gauss function is the singular endpoint.

    def series(u,v):
        row=[acb(1)]
        for n in range(N-1):row.append(row[-1]*(u+n)/(v+n))
        return acb_poly(row)
    def cont(u,v):
        d=v-u-1
        return [(acb(0),series(u,1-d)*((v-1)/d)),
                (d,series(v-1,acb(1))*(v.gamma()*(-d).gamma()*u.rgamma()))]
    def fold(p,arr):
        return sum(c/r/(1<<i) for i,c in enumerate(arr) if i<N and (r:=p+i))*acb(2)**(-p)
    def times(P,Q):return (P*Q).truncate(N)
    L=2*h-1
    c=3*h-3


    @lru_cache(None)
    def phi(key,right):
        if key=='1':return [(acb(0),acb_poly([1]))]
        if key=='P':
            if not right:
                return [(d,acb_poly([c*v/(L+d+n) for n,v in enumerate(Y)])) for d,Y in phi('L-1',False)]
            T=phi('L-1',True)[0][1]
            y=[c*integrate(L,acb(1),'L-1')]
            for n in range(N-1):y.append(((L+n)*y[-1]-c*T[n])/(n+1))
            return [(acb(0),acb_poly(y))]
        v=2*h+int(key[1:])
        return [(acb(0),series(h,v))] if right else cont(h,v)
    def integrate(a,b,key,W=None,d=None):
        tot=acb(0)
        for right in [False,True]:
            p,q=(b,a) if right else (a,b)
            g=[(acb(0),acb_poly([1]))] if W is None else (cont(W,W+d) if right else [(acb(0),series(W,W+d))])
            for dx,X in phi(key,right):
                P=times(X,series(1-q,acb(1)))
                for dy,Y in g:tot+=fold(p+dx+dy,times(P,Y))
        return tot if W is None else tot*B(W,d)
    return integrate
def loadrows():
    return json.loads((ROOT/'results/v4r_more.json').read_text())['pairs']
def core(h,grid,terms,N):
    integrate=moments(h,N)
    a0,b0,d0=2*h,2*h-3,2*h+2
    w0=4*h-6
    @lru_cache(None)
    def M(i,j,key):
        if key=='1':return B(a0+i,2*h+j)
        if j>-3:return M(i,j-1,key)-M(i+1,j-1,key)
        return integrate(a0+i,2*h+j,key)
    @lru_cache(None)
    def rec(key):
        # Z[s] = integral w^(w0+s-1) (1-w)^(d0-1) H_key(w)
        if key=='B':
            Z=[B(w0,d0)]
            for s in range(terms+8):Z.append(Z[-1]*(w0+s)/(w0+s+d0))
            return Z
        Z=[integrate(a0,b0,key,w0,d0)]
        T=rec('B')
        A=a0
        C=a0+b0
        y=M(0,-3,key)
        if key.startswith('L'):
            A+=h+int(key[1:])-1
            C-=h
            c=2*h+int(key[1:])-1
            G=rec('1')
        if key=='P':
            A-=2*h-1
            C-=2*h-1
            c=3*h-3
            G=rec('L-1')
        S=(C-1)*y
        if key=='P':S+=c*M(0,-3,'L-1')
        for s in range(terms+8):
            t=(w0+1-C+s)*Z[-1]+S*T[s]
            if key=='P':t+=c*(G[s+1]-G[s])
            if key.startswith('L'):t-=c*G[s+1]
            Z.append(t/(w0+d0-A+s))
        return Z
    @lru_cache(None)
    def rising(W):
        a=4*h+W
        y=[acb(1)]
        for n in range(terms):y.append(y[-1]*(a+n)/(n+1))
        return y
    @lru_cache(None)
    def ZG(key,offset,W):
        V=rec(key)
        P=rising(W)
        assert offset>=0
        poly=acb_poly([v*t for v,t in zip(V[offset:],P)])
        return [poly(z) for z in grid]
    @lru_cache(None)
    def ZH(key,d,offset,W):
        U=ZG(key,offset,W)
        if d==2:return U
        assert d==3
        return [x-y for x,y in zip(U,ZG(key,offset+1,W))]
    @lru_cache(None)
    def GL(key,d,i,W):
        off=W+6-i
        vals=ZH(key,d,off,W)
        for r in range(i):
            t=M(r,-3,key)
            vals=[x-t*y for x,y in zip(vals,ZH('B',d,off+r,W))]
        return vals
    @lru_cache(None)
    def kern(i,j,d,W,v,key):
        if not v:
            A=4*h+W
            D=2*h+d
            c=M(i,j,key)*B(A,D)
            return [c*z.hypgeom_2f1(A,A,A+D) for z in grid]
        assert v==1
        if j==-3:return GL(key,d,i,W)
        return [x-y for x,y in zip(kern(i,j-1,d,W,v,key),kern(i+1,j-1,d,W,v,key))]
    return kern
def exact_more(e,grid,terms=11000,N=180,pairs=None):
    if pairs is None:pairs=loadrows()
    h=1-e
    grid=list(map(acb,grid))
    kern=core(h,grid,terms,N)
    out={}
    for name,rows in pairs.items():
        vals=[acb(0) for z in grid]
        for (l,j,*key),num,den in rows:
            r=acb_poly(num)(e)/acb_poly(den)(e)
            for i,(z,g) in enumerate(zip(grid,kern(*key))):
                vals[i]+=r*z**l*(1-z)**(2*h+j)*g
        out[name]=[t*pref(h,z) for t,z in zip(vals,grid)]
    return out

def group_more(data):
    keys=list(data)
    def part(name,sel):
        data[name]=[sum(v) for v in zip(*(data[k] for k in keys if sel(*map(int,k.split('_')))))]
    part('same',lambda r,s:s>=6 and (r==3)==(s<11))
    part('opposite',lambda r,s:s>=6 and (r==3)!=(s<11))
    part('AB',lambda r,s:s<6)
    part('overlap_mi3_PPa',lambda r,s:r==2 and (s==5 or s>=13))
    part('total',lambda r,s:True)
    return data
def extract(grid,n,dps,terms,N,radius):
    ctx.dps=dps
    r=acb(1)/radius
    result={}
    for t in range(n//2+1):
        e=r*(acb(2*t)/n).exp_pi_i()
        weight=1 if t in (0,n//2) else 2
        vals=group_more(exact_more(e,grid,terms,N))
        for key,seq in vals.items():
            if key not in result:result[key]=[[arb(0)]*6 for z in grid]
            for row,v in zip(result[key],seq):
                for j in range(6):row[j]+=(v*e**(5-j)).real*weight/n
    return result
def run():
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    configs=[[18,44,8800,155,64],[26,60,12800,225,80]]
    start=time.time()
    low=extract(grid,*configs[0]);print('lo',time.time()-start,flush=True)
    high=extract(grid,*configs[1]);print('hi',time.time()-start,flush=True)
    out={}
    err=0
    pole=0
    for k,arr in high.items():
        data=[]
        for z,a,b in zip(grid,arr,low[k]):
            assert all(t.is_finite() for t in a)
            diff=max(float(abs(t-u)/(1+abs(t))) for t,u in zip(a,b))
            err=max(err,diff)
            pole=max(pole,float(abs(a[0])),float(abs(a[1])))
            data.append(dict(z=z,laurent=[t.mid().str(26,radius=False) for t in a[2:]],change=diff))
        out[k]=data
    print('error, eps^-5,-4',err,pole,out['total'][4])
    obj=dict(status='Bare CDR PP A3,B1 x both S,T currents plus A1 B1 and A3 B3, FAf. mu=Q, Born, a=alpha_s/(2 pi). Four pairs overlap mi3.',powers=[-3,-2,-1,0],configs=configs,
        config_order='Cauchy count, dps, G truncation, half-interval truncation, inverse radius',max_change=err,max_abs_eps_m5_m4=pole,points=out)
    (ROOT/'results/v4r_pp_more.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()
