"""A second exact reduction of the remaining central pentagons."""
from v20backgap12_mirror import *
def regroup(data):
    dset=defaultdict(lambda:P([]))
    for c,t,w in data:
        for h,n in split(t):
            if not connected(h):continue
            key=min((tuple(j for j in idx if s[j]<0),s)for s in (permute(h,q)for q in perms))
            if not any(j<7 for j in key[0]):continue
            dset[key[0],c,key[1]]+=w*n
    out=defaultdict(list)
    for (fs,c,t),p in dset.items():
        if p:out[fs].append((c,t,p))
    return out
def prep(k):
    for fs,rows in sorted(reflected_families(k).items()):
        if len(fs)!=4:continue
        for c,t,w in rows:
            if fs[-3:]==(14,15,17):
                for j in (15,16,18):
                    yield c,touch(touch(t,j,1),21,-1),w
            else:
                yield c,t,w
def report(d):
    for fs,rows in sorted(d.items()):
        print(tag(fs),len(rows),Counter(tuple(i+1 for i,v in enumerate(t[7:14])if v<0)for c,t,q in rows),flush=True)
def action(fs,t):
    return ((fs[-1]==20 and t[13]<0)
            or (fs==(2,14,17,20) and t[10]<0)
            or fs==(2,4,15,17))

def second(k):
    out={}
    for fs,rows in regroup(prep(k)).items():
        sub=[(c,t,p)for c,t,p in rows if action(fs,t)]
        if sub:out[tag(fs)]=sub
    return out

def new(k):
    for fs,rows in regroup(prep(k)).items():
        for c,t,p in rows:
            if action(fs,t):t=t[7:14]+t[:7]+t[14:]
            yield c,t,p
if __name__=='__main__':
    for k in (3,2):
        print('flips',k,[(f,len(a))for f,a in second(k).items()])
        report(regroup(new(k)))
