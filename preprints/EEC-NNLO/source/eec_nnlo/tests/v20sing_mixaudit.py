from v20sing_mix_series import *
def audit(z,n,kind='legendre'):
    pts=coords(n,kind)
    out=[]
    for tag,p,W in chart(z,*pts):
        q=stable(p,z,'double')
        y=stable(p,z,'long')
        A,B,r,d,m,a,b=p
        l=z/(1-z);T=l+r*A
        H=l*A*m/(r*r*T)
        h=l*(m+d)/r/T;j=B/r
        D=(h-j)**2+4*H
        e=A*m/T
        err=abs(W*(q[:,1]-y[:,1]))
        ids=np.argsort(-err)[:2]
        print(tag,len(W),np.sum(W*(q[:,1]-y[:,1])),sum(err),[(err[i],H[i],D[i],r[i],A[i],B[i])for i in ids],flush=True)
        for limit in (1.e-8,1.e-9,1.e-10):
            bad=H<limit
            print(limit,np.sum(bad),sum(err[~bad]),end=' ',flush=True)
        print(flush=True)
        out.append([tag,float(W@q[:,1]),float(W@y[:,1]),float(err.sum())])
    return out
if __name__=='__main__':
    print(audit(.5,16))
