"""A1 B3 via a two-axis angular master and one-dimensional recurrences."""
from v4r_eval import ROOT,acb,arb,acb_poly,ctx,json,time,pref,B,lru_cache,basis
from v4r_all import moments
def twoaxis(h,grid,terms,N):
    integrate=moments(h,N)
    t=2-h
    @lru_cache(None)
    def base(i,j,k,sing):
        a,b,d=2*h+i,2*h+j,2*h+k
        if sing:b-=t
        T=a+b-1
        w=T-1
        M=B(a,b)
        K=integrate(a,b,'1',T,d)
        A=B(T,d)
        P=R=K
        f=g=M
        p=acb(1)
        out=[P]
        for n in range(terms):
            L=T+n
            K1=((L+1-a-b)*K+(a+b-1)*M*A)/(L+d-a)
            if sing:
                p*=(T+n)/(n+1)
                out.append(p*K1)
            else:
                # shift the w exponent of the current f_n by one
                shifted=((L+1-a-b+t)*P+((a+b-t-1)*f+t*g)*A-t*R)/(L+d-a)
                p*=(w+n)/(n+1)
                R+=p*K1-g*A
                g=((n+a+w)*g+(a+b-1)*p*M)/(n+a+b)
                f=((n+1+w)*f+t*g)/(n+1+t)
                P=((n+1+w)*shifted+t*R)/(n+1+t)
                out.append(P)
            K=K1
            A*=L/(L+d)
        poly=acb_poly(out)
        return [poly(z) for z in grid]
    def result(i,j,k):
        reg=base(i,j,k,False)
        irr=base(i,j,k,True)
        return [(1-h)/t*x+z**(-t)*h.gamma()*t.gamma()*y for z,x,y in zip(grid,reg,irr)]
    return result
def loadrows():
    return json.loads((ROOT/'results/v4r_ab.json').read_text())['pairs']['0_5']
def exact_ab(e,grid,terms=12000,N=170):
    h=1-e
    grid=list(map(acb,grid))
    single=basis(h,grid,terms,N)
    double=twoaxis(h,grid,terms,N)
    vals=[acb(0) for z in grid]
    for (l,j,ia,ib,d,n,v,both),num,den in loadrows():
        r=acb_poly(num)(e)/acb_poly(den)(e)
        G=double(ia,ib,d) if both else single(ia,ib,d,n,v)
        for i,(z,g) in enumerate(zip(grid,G)):vals[i]+=r*z**l*(1-z)**(2*h+j)*g
    return [t*pref(h,z) for t,z in zip(vals,grid)]
def extract(grid,n,dps,terms,N,radius):
    ctx.dps=dps
    r=acb(1)/radius
    result=[[arb(0)]*6 for z in grid]
    for t in range(n//2+1):
        e=r*(acb(2*t)/n).exp_pi_i()
        vals=exact_ab(e,grid,terms,N)
        for row,v in zip(result,vals):
            for j in range(6):row[j]+=(v*e**(5-j)).real*(1 if t in (0,n//2) else 2)/n
    return result
def run():
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    configs=[[18,39,8500,145,64],[26,56,12800,205,80]]
    start=time.time()
    low=extract(grid,*configs[0]);print('lo',time.time()-start,flush=True)
    high=extract(grid,*configs[1]);print('hi',time.time()-start,flush=True)
    rows=[]
    err=0
    pole=0
    for z,a,b in zip(grid,high,low):
        assert all(t.is_finite() for t in a)
        diff=max(float(abs(t-u)/(1+abs(t))) for t,u in zip(a,b))
        err=max(err,diff)
        pole=max(pole,float(abs(a[0])),float(abs(a[1])))
        rows.append(dict(z=z,laurent=[t.mid().str(26,radius=False) for t in a[2:]],change=diff))
    print('error, eps^-5,-4',err,pole,rows[4])
    obj=dict(status='Bare CDR PP A1 B3, FAf. mu=Q, Born, a=alpha_s/(2 pi).',powers=[-3,-2,-1,0],configs=configs,
        config_order='Cauchy count, dps, G truncation, half-interval truncation, inverse radius',max_change=err,max_abs_eps_m5_m4=pole,points=rows)
    (ROOT/'results/v4r_pp_ab.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()
