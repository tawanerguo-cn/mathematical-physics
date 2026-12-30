"""Linear reduction search on the transverse angular graph of central faces."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20jetr import ring,getset,deg,split,reduce1,pp
from v20connection import flags
from itertools import combinations,product
from collections import Counter

def graph(case,neg,style=0,opts=0):
    C=ring();o=C.constant(1)
    z,r,t,w,a,c,f,p=C.gens()[:8];S=1+z
    F=[S];l=o;g=h=o-1
    if case==11:
        if style==0:
            F.extend([1+r+t,1+r*S*(1+t*w)])
            g=(1+t)*w;h=t*w
        if style==1:
            F.extend([1+r,(1+t)*S*r*(1+t*w)+1,1+t])
            g=(1+t)*w;h=t*w
        if style==2:
            F.extend([1+r+t,1+t,1+t+r,t+1+r*S*(1+t+t*w)])
            g=w;h=t*w
            # g = (1+t)w in the unscaled chart
            l=1+t;g*=l
        if style==3:
            F.extend([1+r,(1+t)*S*r+1+t*w*S*r+1,1+t])
            g=(1+t)*w;h=t*w;l=1+t
        if style==4:
            g=w+t;h=t
            F.extend([g,1+r,S*r*g*(1+t)+w])
    if case==21:
        g=h=w
        F.append(1+w)
    if case==9:
        g=(1+t)*w;h=t*w
        F.append(1+t)
    if case==7:
        F.extend([1+t,z+S*t])
    if 3 in neg:
        g+=p;h+=p
    if 0 in neg:
        g+=a*(g if opts&1 else o)
    if 1 in neg:
        h+=c*(h if opts&2 else o)
    if 2 in neg:
        if opts&4:
            l*=1+f;g*=1+f;h*=1+f
        else:l+=f
    U=g+z*h+S*l
    P=S*g*h+(z*g+h)*l
    F.extend([U,P])
    return getset(F)

def search(F,zlast=True,positive=True,lim=19,maxroots=7):
    axes=tuple(j for j in range(12)if any(deg(k)[j]for k in F))
    best=None
    def visit(S,X,order,layers,cost):
        nonlocal best
        if not X:
            bad=[]
            for i,L in enumerate(layers):
                a=flags(L,order[i+1:])
                if any(c!=1 for q in a for j,c in q):bad.append((i,tuple(str(c)for q in a for j,c in q)))
            kind=0 if not bad else 1 if len(bad)==1 and bad[0][0]==len(order)-1 else 2
            u=(kind,cost,order,tuple(map(len,layers)),tuple(bad))
            if best is None or u<best:best=u
            return
        if len(S)>lim:return
        for j in X:
            if zlast and len(X)>1 and not j:continue
            keys=[t for t in S if deg(t)[j]]
            if not keys or len(keys)>maxroots or any(deg(t)[j]>1 for t in keys):continue
            if positive and any(c<0 for t in keys for _,c in t):continue
            if best and best[0]==0 and cost*len(keys)>best[1]:continue
            visit(reduce1(S,j),tuple(a for a in X if a!=j),(*order,j),(*layers,tuple(split(t,j)for t in keys)),cost*len(keys))
    visit(F,axes,(),(),1)
    return best
def examples():
    for idx in (0,7,9,21,11):
        for neg in ((),(0,),(1,),(3,),(0,1),(0,3),(1,3),(0,2),(1,2),(3,2)):
            if idx not in (11,21)and 2 in neg:continue
            V=[]
            for st in (0,1,3,4)if idx==11 else(0,):
                for opt in (0,3)if idx in (9,11,21)else(0,):
                    G=graph(idx,neg,st,opt)
                    q=search(G)
                    if q:V.append((q,st,opt))
            print(idx,neg,min(V)if V else None,flush=True)
if __name__=='__main__':examples()
