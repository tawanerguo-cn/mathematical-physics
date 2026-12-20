"""Boundary coordinates checked against the original five spinor columns."""
from itertools import combinations
import numpy as np
from v20np5fa_real import cells,record
from v20np5fa_four import numerator
from v20np5fa_pair import correction_rows
def cluster(c,axis):
    m,n,k,i,j,t,h,en,s=c[:9]
    if not t:
        u=(i+(1 if h&1 else -1))%5;v=(j+(1 if h&2 else -1))%5
        if (axis==0 and s==2)or(axis==1 and s==1):return [i,j,u]
        return [i,u]if axis==0 else[j,v]
    l=(i-1)%5;r=(j+1)%5
    if axis==0:return [[l,i],[l,i],[j,r],[i,j],[i,j]][t-1]
    return [[l,i,j],[j,r],[r,i,j],[l,i,j],[r,i,j]][t-1]
def state(rec):
    y=rec[6:31].reshape(5,5)
    p=y[:,0]+1j*y[:,1];q=y[:,2]+1j*y[:,3];e=y[:,4]
    B=rec[31:].reshape(10,2)
    s=np.zeros((5,5))
    for h,(i,j)in enumerate(combinations(range(5),2)):
        s[i,j]=s[j,i]=e[i]*e[j]*np.sum(B[h]**2)
    return s
def test_planes():
    Q=numerator();powers=np.array([list(map(int,h))for h,w in Q.terms()])
    weights=np.array([float(int(w.p))/int(w.q)for h,w in Q.terms()])
    def n4(a,b,c,d,e,f):
        reg=weights@np.prod(np.array([a,b,c,d,e,f])[None,:]**powers,axis=1)
        return (reg+2*b*e*(b*e-c*d)**2*(a+b+c+d+e+f)/f)/((b+c+f)*(d+e+f))**2
    count=np.zeros(2,int);err=np.zeros(3)
    for c in cells(True,False):
        m,n,k,i,j,t,h,en,s=c[:9]
        if t and h:continue
        for axis in [0,1]:
            if not c[10]&(4<<axis):continue
            g=sorted(cluster(c,axis))
            assert max(g)-min(g)==len(g)-1
            G=[[a]for a in range(5)if a not in g]+[g]
            G.sort()
            P=G.index(g);L=(P-1)%len(G);R=(P+1)%len(G)
            D=(P+2)%len(G)
            for rad in [.19,.72]:
                X=np.tile([.15,.25,rad,rad,.4,.61,.23],(2,1))
                small=1e-26
                X[:,axis+2]=small
                X[1,5+axis]+=.25
                if axis and t==2:X[1,5]-=.25
                r=record(.72,c,X,mode=128+64+8192)
                assert np.min(r[:,0])>0
                S=state(r[0])
                A=np.array([[S[np.ix_(a,b)].sum()for b in G]for a in G])
                rho=A[P,L]*A[P,R]/A[L,R]
                x=S.sum(1);x=x/x[g].sum()
                have=max(S[a,b]/(x[a]*x[b])for a,b in zip(g,g[1:]))/small
                if len(g)==2:
                    remain=[u for u in (i,j)if u not in g]
                    if remain and remain[0]not in G[D]:
                        rho*=A[P,D]*A[L,R]/max(A[P,L]*A[R,D],A[P,R]*A[L,D])
                    B=A[np.ix_([0,3,1,2],[0,3,1,2])]
                    p=n4(*B[np.triu_indices(4,1)])
                    q=(1+x[0]**2 if 0 in g else 1+x[4]**2 if 4 in g else 2*(1-x[g[0]]*x[g[1]])**2)
                    err[2]=max(err[2],abs(r[:,5].mean()/(p*q)-1))
                elif t in (3,5):
                    rho/=abs(1+np.sqrt(rad)*np.exp(2j*np.pi*(X[0,5]-.5)))**2
                err[len(g)-2]=max(err[len(g)-2],abs(have/rho-1))
                count[len(g)-2]+=1
    print('plane counts',count,'errors',err,flush=True)
    assert np.max(err)<1e-8
def test_reference():
    from mpmath import mp
    with mp.workdps(30):
        for u in [.13,.79,.98]:
            for fl in [0,1]:
                a,b=correction_rows(fl)
                P=lambda x:2*(1/(x*(1-x))-2+x*(1-x)) if fl else (1+x*x)/(1-x)
                F=lambda x:P(x)*2*u*x*(1-x)/(1-2*u*x*(1-x))
                L=lambda x:2*mp.log(x*(1-x) if fl else 1-x)
                v=mp.quad(F,[0,1])/(2 if fl else 1)
                w=mp.quad(lambda x:F(x)*L(x),[0,1])/(2 if fl else 1)+v*(mp.mpf(11)/6 if fl else mp.mpf(3)/2)
                for row,q in [(a,v),(b,w)]:assert abs(np.polyval(row[::-1],u)-q)<1e-12
if __name__=='__main__':test_planes();test_reference()
