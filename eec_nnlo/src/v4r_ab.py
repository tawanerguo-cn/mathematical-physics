"""Full-dimensional two-axis PP projection. A1 B3 genuine double denominator."""
from v4r_project import *
from mi3_reduce import inv
Mctx=fmpq_mpoly_ctx.get(tuple("ABRmtXYijd"))
AA,BB,RR,mm,tt,XX,YY,ii,jj,dd=Mctx.gens()
X1=AA-XX; X2=BB-YY; X5=mm*tt; ss=mm*(1-tt)
SS=(RR,(X1+ii)/2,(X1-ii)/2,XX,(X2+jj)/2,(X2-jj)/2,YY,ss,(X5+dd)/2,(X5-dd)/2)
GG=((X1*X1,X1*X2-2*ss*RR,X1*X5-2*ss*XX),
    (X2*X1-2*ss*RR,X2*X2,X2*X5-2*ss*YY),
    (X5*X1-2*ss*XX,X5*X2-2*ss*YY,X5*X5))
@lru_cache(None)
def kwick(ex):
    if not sum(ex):return Mctx.constant(1)
    if sum(ex)%2:return Mctx.constant(0)
    i=next(i for i in range(3) if ex[i])
    e=list(ex);e[i]-=1
    result=Mctx.constant(0)
    for j in range(3):
        if e[j]:
            g=e.copy();g[j]-=1
            result+=GG[i][j]*e[j]*kwick(tuple(g))
    return result
def pair(r,s):
    data=q.load()
    i,j,idx,mom,sign,den,w=next(row for row in data['pairs'] if tuple(row[:2])==(r,s))
    D=defaultdict(q.new)
    for power,v,n in data['kernels'][idx]:
        D[power]+=prod(q.dot(mom[e],mom[f]) for e,f in v)*int(sign*n*w[1])*F(1,128)
    H=defaultdict(lambda:Mctx.constant(0))
    for power,pol in D.items():
        for v,w in pol.compose(*SS).terms():
            H[power,sum(v[7:])]+=Mctx.term(w,v[:7]+(0,0,0))*kwick(v[7:])
    out=defaultdict(lambda:ZERO)
    for (power,n),pol in H.items():
        c=Q([4,-2])**power,prod((Q([3+j,-2]) for j in range(0,int(n),2)),start=Q([1]))
        for v,x in pol.terms():
            k=tuple(map(int,v[:7]))
            out[k]=add(out[k],scale(c,x))
    return {k:v for k,v in out.items() if v[0]},den
def proj():
    terms,den=pair(0,5)
    out=defaultdict(lambda:ZERO)
    for (a,b,r,m,t,ix,iy),coef in terms.items():
        ix-=1;iy-=1;m-=2
        fc=mul(coef,beta(2,1,t+ix+iy,-2))
        if iy<0<=ix:a,b,ix,iy=b,a,iy,ix
        if ix==iy==-1:
            # B(h-1,h-1)/B(h,h) * 2F1(1,1;h;1-Z)
            fc=mul(fc,beta(1,1,-1,-1))
            for e in range(b+1):
                key=(e+r,a-1+m-1,a+r,m+e,b+r,1,1,1)
                out[key]=add(out[key],scale(fc,comb(b,e)))
        else:
            for n in range(iy//2+1):
                w=(C+E)**b*Lmean(iy,n)
                fac=mul(fc,weight(0,0,n,0,0,0))
                for v,x in w.terms():
                    c,e,iu=map(int,(v[1],v[2],v[6]))
                    key=(e+r,a+ix+m-1,1+a+ix+r,m+e,1+c+e+r,1,1,0)
                    out[key]=add(out[key],scale(mul(fac,beta(1,1,ix+iu,0)),x))
    return {k:v for k,v in out.items() if v[0]}
if __name__=='__main__':
    o=serial(proj())
    print('A1 B3 rows',len(o))
    write('v4r_ab.json',dict(note='A1 B3, FAf. Same index order as v4r_angles, plus double axis flag.',pairs={'0_5':o}))
