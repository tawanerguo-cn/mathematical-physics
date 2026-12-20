"""Prepare all available i=1 terms from the remaining pentagon families.
This does not assign a value to a nonzero unreduced five-line remainder."""
import json
from v20jric import *

def charts(pw,det):
    p,q,f,x,y,r,v,w,d,g=map(int,pw)
    j=2-det
    if q<0 and f<0:
        assert q==f==-1
        for a,c in ((q,0),(0,f)):
            for key,t,b0,wt in charts((p,a,c,x,y,r,v,w,d,g),det):
                yield key,t-1,b0,wt
        return
    if q<0 or w<0:
        j=(0,2,1)[j]
        q,f=f,q;x,y=y,x;v,w=w,v
    assert q>=0 and f>=-2 and w>=0
    for i in range(w+1):
        # 1-y=x+r, and 1-r=(1-t)/(1-tu) is included as a t shift.
        yield j,0,(p,q,f,x+i,y,r+w-i,v,d,g),comb(w,i)

def records(c,E):
    out=defaultdict(R)
    for det in range(3):
        for pw,nu,eta,A,val in fullterms(c,E,1,det):
            nu=tuple(map(int,nu))
            for j,t,a,w in charts(pw,det):
                p,q,f,x,y,r,v,d,g=a
                u=x+int(j!=2);z=y+int(j!=1);h=r+int(j!=0)
                data=(1+q+f+h-2*g+t,1+p+u+z+v-2*g+d,-g,h-g,-2-h-u-z-v+2*g-d)
                out[j,data,u,z,v,f,q,g,nu,eta,A]+=w*val
    return {k:v for k,v in out.items() if v}
def bychart(raw,j):
    n,Gn=norm()
    for (h,data,x0,y0,v,f,q,g,nu,eta,A),val in raw.items():
        if h!=j:continue
        u,H,L=alpha(nu,eta,A,g)
        coeff=n*u*val*Q(-1,4)**g
        yield data,x0,y0,v,f,q,g,combine(Gn,H),coeff,L
def materialize(raw,j):
    D={}
    for power,x0,y0,v,f,q,g,G,coeff,L in bychart(raw,j):
        for (i,k,h0,h1,l),a in angular(j,f,q,g).items():
            ww=coeff*a
            for (d,u),w in L.items():
                e=add(power,add(d,(0,0,i,0,0)))+(0,k+x0-g,y0-g,h0,h1,v)
                addterm(D,(e,l*6+u,G),cv(w*ww))
    return D

def review():
    counts=[]
    for c,E in families():
        residuals=[len(primitive(c,E,d)[1])for d in range(3)]
        if not any(residuals):continue
        table=records(c,E);dims=[];n=[]
        for j in range(3):
            minima=[];terms=0
            for data,x0,y0,v,f,q,g,G,coeff,L in bychart(table,j):
                w=angular(j,f,q,g)
                minima.append(coeff.val()+min(a.val()for a in w.values())+min(a.val()for a in L.values()))
                terms+=1
            dims.append(terms);n.append(min(minima,default=9))
        counts.append(dict(color=c,E=E,remainder=residuals,counts=dims,minima=n))
    print('additional',len(counts),min(min(t['minima'])for t in counts),flush=True)
    path=results/'v20jric_extra_review.json'
    path.write_text(json.dumps(dict(scope='Only already generated i=1 terms. Five-line remainders are not accounted for.',families=counts),indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':review()
