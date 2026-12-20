from v20na_pscheck import *
import v20na_psang as q
from collections import defaultdict
from mpmath import mp
def numeric(P,eps=0,raw=False):
    X,A,B,s,v,C,F=map(mp.mpf,P)
    args=(mp.mpf(0),)*3+(X,A,B,s,v,C,F)
    E0=[X/2,B/2,F/2]
    E=[X/2,B/2,s+B/2,B/2+s,s+A+B/2,s+A+(X+B)/2,(B+F)/2,F/2]
    co=[[int(str(p.derivative(i)))for i in range(3)]for p in q.line]
    z0=[[0,A*v/2,C*v/2],[A*v/2,s*v,0],[C*v/2,0,-s*v]]
    D=[[sum(co[i][k]*co[j][l]*(E0[k]*E0[l]-z0[k][l])for k in range(3)for l in range(3))for j in range(8)]for i in range(8)]
    for i in [0,6]:E[i]*=1+2*eps
    M=[[E[i]*E[j]-D[i][j]for j in range(8)]for i in range(8)]
    old=(q.E,q.gram,q.dot,q.R)
    q.E,q.gram,q.dot,q.R=E,M,D,mp.mpf
    q.regulated=bool(eps)
    q.scalar.cache_clear();q.moment.cache_clear()
    def evalpoly(g):
        return sum(mp.mpf(int(a.numerator))/int(a.denominator)*prod(x**int(e)for x,e in zip(args,m))for m,a in g.terms())
    def atom(key):
        if key=='e':return mp.mpf(1)
        idx=[q.label.index(v)for v in key]
        i=idx[0]
        if len(idx)==1:
            r=mp.sqrt(D[i][i]);return mp.log((E[i]+r)**2/M[i][i])/(2*r)

        j=idx[-1]
        if idx.count(j)>idx.count(i):i,j=j,i
        d,e,c=M[i][i],M[j][j],M[i][j]
        if not eps and (i in [0,6]or j in [0,6]):
            if j in [0,6]:i,j=j,i;d,e=e,d
            if j in [0,6]:return mp.log(c/(2*E[i]*E[j]))/c
            W=mp.log((c/E[i])**2/e)
            return W/(2*c)if len(idx)==2 else ((W-2)*E[i]/c+2*E[j]/e)/(2*c)
        r=mp.sqrt(c*c-d*e);J=mp.log((c+r)**2/(d*e))/(2*r)
        if len(idx)==2:return J
        return ((c*E[j]-E[i]*e)*J-E[j]+c*E[i]/d)/(r*r)
    try:
        z=defaultdict(mp.mpf);mom={}
        for (mode,j,l,n),(p,d)in parts().items():
            ds=tuple(sorted(([0]if j==1 else [5]*max(0,j-1))+[l]*n+[6]*mode))
            for ps,g in q.terms(p):
                terms=q.moment(ds,ps)
                w=evalpoly(g)/evalpoly(d)
                def integral(T):return sum(v*atom(k)for k,v in T.items())
                t=integral(terms)
                z[mode,j,l,n]+=w*t
                mom[ds,ps]=t
        return z,mom
    finally:
        q.E,q.gram,q.dot,q.R=old;q.regulated=False
        q.scalar.cache_clear();q.moment.cache_clear()
if __name__=='__main__':
 mp.dps=60;P=node(.5,.4,.3,.5,.3,.4)
 for g in [0,mp.mpf('.000001')]:
    z,m=numeric(P,g);w,_=numeric((*P[:5],-P[5],-P[6]),g)
    print(float(sum(z.values())+sum(v for k,v in w.items()if k[0])),float(sphere(*P)))
