"""Use the mirror correction on all high-dimensional faces where rank drops."""
from v20backgap12_fan import *
def reflected_families(k,ori=True):
    d=families(k);dset=defaultdict(lambda:P([]))
    for fs,rows in d.items():
        if len(fs)<4 or not H(fs).U:continue
        for c,t,w in rows:
            p=sum(i<0 for i in t[:7]);q=sum(i<0 for i in t[7:14])
            if not q:continue
            if q<p and ori:t=t[7:14]+t[:7]+t[14:]
            for h,n in split(t):
                if not connected(h):continue
                key=min((tuple(j for j in idx if s[j]<0),s)for s in (permute(h,q)for q in perms))
                if not any(j<7 for j in key[0]):continue
                dset[key[0],c,key[1]]+=w*n
    out=defaultdict(list)
    for (fs,c,t),p in dset.items():
        if p:out[fs].append((c,t,p))
    return out
def inputs(k):
    tab={fs:rows for fs,rows in families(k).items() if len(fs)==3}
    rt=reflected_families(k)
    for fs,rows in tab.items():yield tag(fs),fs,rows
    for fs,rows in rt.items():yield 'm_'+tag(fs),fs,rows
def residual(k,keys=None):
    for n,fs,rows in inputs(k):
        if keys and n not in keys:continue
        h=H(fs);q=groups(h,rows)
        if not q:continue
        floor,tab=q
        yield n,floor,Geo(h,tab).bounds()
def interface(k,nmax=4,nmin=2):
    for fs,rows in sorted(reflected_families(k).items()):
        if not nmin<=len(fs)+1<=nmax:continue
        h=H(fs);ans=h.expand(rows)
        if ans:
            num,floor,u,v,a=ans
            yield tag(fs),num,floor,h.U,h.V,h.B,a,u,v
if __name__=='__main__':
    install(855)
    for k in (2,3):
        for fs,d in sorted(reflected_families(k).items(),key=lambda y:(len(y[0]),y[0])):
            if H(fs).U:print(k,tag(fs),len(d),len(set(c for c,t,w in d)),flush=True)
