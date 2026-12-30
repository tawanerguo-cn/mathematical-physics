"""Real-coordinate data for the all-mass PS and SS exterior charts."""
from v20ab_rrnode import atlas
import numpy as np
from collections import Counter
def charts(kind):
    for k in atlas()[kind]['data']:
        for e in k['charts']:yield k['bits'],e
def geom(kind,z,b,e,xi):
    d=np.array(e['M'])
    x=np.prod(xi[:,None,:]**d[:,:,None],axis=0)
    x[(2 if kind=='SS' else 0):]*=.5
    b=np.array(b)[:,None]
    U=np.where(b,1-x,x);V=np.where(b,x,1-x)
    if kind=='PS':
        w,v,t,l=U
        ow,ov,s,h=V
        g=w*v;d=ow+w*ov;R=s+t*d;S=s*R
        A=w+z*ow*ov;B=ow*(1-z+z*v);C=ov*(z+(1-z)*w);D=s+t*B
        u=t*t*g;alpha=t*S*A/D;beta=t*(B*(s+t*R)+s*s*g)/D;G=t*t*S*B*C/D**2
    else:
        y,r,t,l=U
        r=r/2
        _,_,s,h=V
        X=y/(1+np.sqrt(1-z));Y=(1-X)/(1-z*X)
        g=z*X*Y;d=1-g;R=1-t*g;S=s*R
        u=t*t*g;alpha=t*(g*s+d*r);beta=t*(g*s+d*(1-r));G=t*t*d*d*r*(1-r)
    return S,u,alpha,beta,G,l,h
def chi(kind,z,b,e,xi):
    S,u,A,B,G,x,y=geom(kind,z,b,e,xi)
    out={}
    for j,(l,h) in enumerate([(x,y),(y,x)] if kind=='PS' else [(x,y)]):
        C=B+l*A;sig=h*S
        mD=u+C/2;mE=mD+h*A+sig/2
        dD=u*(u+C+l*S);dE=u+h*A
        c=dD+h*A*mD+sig*(u+l*A)/2
        a=u*u+u*C+(B*B+(l*A)**2)/2+l*G+h*A*mD+sig*(u+B)/2
        k=str(j)+'_'
        out[k+'D']=dD/mD**2
        out[k+'E']=dE/mE**2
        out[k+'same']=dD*dE/c**2
        out[k+'opposite']=dD*dE/a**2
    return out
def test():
    p=np.array([.00001,.08,.2,.4,.65,.9,.99999])
    xi=np.array([v.ravel() for v in np.meshgrid(p,p,p,p)])
    for kind in ['PS','SS']:
        counts=Counter()
        incid=Counter()
        for b,e in charts(kind):
            T=chi(kind,.5,b,e,xi)
            bad=[]
            for k,v in T.items():
                if k=='0_same' or not any(e['chi'][k]):continue
                counts[k,round(float(np.max(v)),2)]+=1
                if np.max(v)>.999:bad.append(k)
            incid[tuple(bad)]+=1
        print(kind,incid)
        for k in T:
            print(k,[(r,v) for (g,r),v in counts.items() if g==k])
if __name__=='__main__':test()
