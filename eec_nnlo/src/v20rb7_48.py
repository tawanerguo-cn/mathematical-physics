"""Shape 48, including denominator pinches at the J=1 boundary."""
from v20rb7_48red import *
from v20rb7_equal import w_reduce,w_integral
from v20rb7_more import build
from v20rb7_horner import fast_shift

def project48(h,table,N,debug=False):
    start=time.monotonic()
    eta=2*h+1
    P=eta-2;nu=4*h;S=2*h-3
    base=inner48(P,nu,S,N)
    red=reduce48(P,nu,S)
    powb=[(h-1)**k for k in range(6)]
    Y=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,(x,q,al,s,t,hp)),terms in table.items():
        if hp<0:continue
        p,v,n,a,d,I=k
        w=mult(eta,p-I)*h**hp/B(h,h)
        for (idx,col,r),f in terms.items():
            Y[k,x+q,-p,al-q,s,t][idx,col]+=w*f*powb[r]
    @lru_cache(None)
    def raw(k):
        p,v,n,a,d,i=k
        return red(n,p-i+2,i,a+d+3,v)
    sigs={k[0]for k in Y}
    xmin=min(raw(k).x for k in sigs)
    jmin=min(raw(k).j for k in sigs)
    if debug:print('shift',xmin,jmin,time.monotonic()-start,flush=True)
    I=eye(7)
    base=Sys(base.A+I*(-xmin-jmin),base.B+I*jmin,base.v*C(2)**jmin)
    @lru_cache(None)
    def weights(k):
        r=raw(k)
        m=monomial(r.x-xmin,r.j-jmin)*(-1)**xmin
        return [p*m for p in r.row]
    D=defaultdict(lambda:AP([]))
    for (k,x,j,al,s,t),row in Y.items():
        W=weights(k)
        for key,w in row.items():
            for i,p in enumerate(W):
                if p:D[k[3],k[4],x,j,al,s,t,key,i]+=p*w
    amin=min(a-p.degree()for (a,d,*_),p in D.items())
    smax=max(a+d for a,d,*_ in D)
    offset=min(k[2]for k in D)
    low=min(k[3]-p.degree()for k,p in D.items())
    hreg=h+C('1e-27'if N<190 else'1e-32')
    F=w_integral(hreg,base,amin,smax,N)

    if debug:print('euler',amin,smax,offset,low,time.monotonic()-start,flush=True)
    Z=defaultdict(lambda:AP([]))
    for (a,d,x,j,b,s,t,key,i),p in D.items():
        for k,v in enumerate(p.coeffs()):
            if not v:continue
            r=monomial(j-k-low,x+k-offset)*(v*(-1)**k)
            Z[a-k,d,b,s,key,i]+=r
            if t:Z[a-k,d,b+1,s,key,i]-=r
    G=fast_shift(hreg,F,Z,amin,smax)
    res=defaultdict(dict)
    for (a,s,key,i),p in G.items():
        for j,v in enumerate(p.coeffs()):
            res[j+low,0,a,s,0][key,i]=v.mid()
    if debug:print('weights',len(res),time.monotonic()-start,flush=True)
    return F,res,offset

def transfer48(h,T,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    table,extra=T
    z0=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,(x,q,al,s,t,hp)),terms in table.items():
        if hp!=-1:continue
        p,v,n,w,d,I=k
        f=mult(2*h+1+p,-I)
        row=z0[(p,v,n,w,d,None),(x,q,al,s,t,0)]
        for key,w in terms.items():row[key]+=f*w
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for func,args in [(project_regular,(h,(z0,extra),N)),(project48,(h,table,N,debug))]:
        F,G,offset=func(*args)
        ans=outer_fast(F,G,offset,h,N,angles,shift,reg)
        for key,row in ans.items():
            for z,val in row.items():out[key][z]+=val
    return out

if __name__=='__main__':
    import sys
    from v20master_rr import collect,evaluate
    T=inputs((48,))
    t=time.monotonic()
    table=full48(T)
    if 'probe' in sys.argv:
        ctx.prec=810
        h=C('1.043').mid()
        print('compiled',time.monotonic()-t,flush=True)
        ans=transfer48(h,table,202,('0.5','M1'),'1e-12','1e-13',True)
        ref=evaluate(collect(T),h-1,154)
        for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)
    else:
        build('48',T,table,transfer48,sys.argv[1:],settings=((8,'.0035',165),(10,'.0018',197)),
              check=((180,'1e-11','1e-12'),(218,'1e-15','1e-16')),precision=840)



