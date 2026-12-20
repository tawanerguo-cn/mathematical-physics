"""Combine the boundary at J=1 and the mass-12 Mellin system."""
from v20rb7_barnes import *
from v20rb7 import terms as oldterms

def full12(entries):
    tab=compile12(entries)
    ex=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in entries:
        for c,n,m,w,d in rows:
            if int(m[7])==0:continue
            u=list(map(int,m));u[7]-=1
            for (wt,pow0),f in oldterms(tuple(k for k in e if k!=12),tuple(u)):
                ex[wt,pow0][idx,colors[c],n]+=f*Q(w,d)
    return tab,dict(ex)

def project_regular(h,table,N):
    tab,extra=table
    eta=2*h+1
    T=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,(x,q,al,s,t,hp)),terms in tab.items():
        if k[-1]:continue
        p,v,n,w,d,_=k
        spec=p,n,w,w+d,v+n-1
        fac=mult(eta,p)*mult(h,w)*mult(h,d)/mult(2*h,w+d)
        fac*=factorial(n-1)/mult(4*h+v+1,n)
        for (idx,col,r),a in terms.items():
            T[spec,x+q,-p,al-q,s,t][idx,col]+=a*fac*(h-1)**r
    for ((p,I,n,a,d,U,hp,l,d0),(x,b0,q,al,s,t)),terms in extra.items():
        spec=p,n,a,a+d,U
        fac=(mult(eta,p-I)*mult(h+l,d0-l)*h**hp*mult(h,a)*mult(h,d)/mult(2*h,a+d)/mult(2*eta+U-n,n))
        for (idx,col,r),w in terms.items():
            T[spec,x+q,b0,al-q,s,t][idx,col]+=w*fac*(h-1)**r
    lim=tuple(a(x) for a,x in zip([min,min,min,max,max],zip(*(k[0]for k in T))))
    F=master(h,lim,N)
    reduc=contig(h,lim,F)
    offset=min(k[1]for k in T)
    M=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,x,b0,al,s,t),row in T.items():
        for (j,i),w in reduc(*k).items():
            for a in range(x-offset+1):
                for m in range(t+1):
                    c=w*comb(x-offset,a)*comb(t,m)*(-1)**(a+m)
                    for key,r in row.items():M[b0+j+a,0,al+m,s,0][key,i]+=c*r
    return F,M,offset

def total(h,T,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    t=time.monotonic()
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for f0,t0 in [(project_regular,T),(project12,T[0])]:
        F,G,offset=f0(h,t0,N)
        if debug:print('project',f0.__name__,len(G),offset,time.monotonic()-t,flush=True)
        v=outer_fast(F,G,offset,h,N,angles,shift,reg)
        for key,row in v.items():
            for z,val in row.items():out[key][z]+=val
        if debug:print('outer',time.monotonic()-t,flush=True)
    return out

if __name__=='__main__':
    import sys
    from v20master_rr import collect,evaluate
    ctx.prec=620
    entries=inputs(tuple(map(int,sys.argv[1:]))or(133,))
    T=full12(entries);h=C('1.043').mid()
    start=time.monotonic()
    ans=total(h,T,176,('0.5','M1'),'1e-12','1e-13',True)
    ref=evaluate(collect(entries),h-1,158)
    for k,row in ans.items():print(k,row['0.5'].str(15),row['M1'].str(15),(row['M1']/ref[k][1]-1).str(8),flush=True)
