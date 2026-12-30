"""All Born-normalized RV11 angular alphabets needed by pentagon division, at arbitrary order."""
from v20rmvglobal_tri import *
def geomrows():
    for pin in (-1,0,1,2,3,4):
        for det,(i,j,k)in enumerate(((2,0,1),(0,2,1),(0,1,2))):
            p=(i,j,k)
            N=tuple(v for j,v in enumerate((0,1,3,7,15))if j!=pin)
            N=tuple(v^N[0]for v in N)
            N=tuple((v&8)+sum(1<<p[j]for j in range(3)if v>>j&1)for v in N)
            I=tuple(i for i,v in enumerate(N)if v<8)
            for B in ((),(5,),(6,),(5,6),(7,),(5,7),(6,7)):
                if pin==-1 and 7 in B:continue
                yield pin,det,(N,I,(),B)
def addpaths():
    T=read('short');D=read('descent');E=read('euler')['entries'];U=read('alternates');V=read('triangle')
    index={tuple(tuple(r[k])for k in ('N','I','R','B')):i for i,r in enumerate(T)}
    out=[]
    for pin,det,A in geomrows():
        i=index.get(A)
        R=dict(pinch=pin,det=det,N=A[0],I=A[1],R=A[2],B=A[3],native=i)
        t=physical(*A)
        if not t:R['kind']='scaleless_plane'
        else:
            H=audit(t)
            if not H:R['kind']='scaleless_lineality'
            elif i is not None and (not E[str(i)][0]['euler']or str(i)in U or str(i)in V):
                R['kind']='table'
            else:
                R['kind']='new'
                dim=1+len(A[1])+len(A[3])
                got=None
                for fix,pivot,z0 in product((2,1,0),A[1],(0,*A[3])):
                    F=physical(*A,fix,pivot,z0)['polys']
                    w=paths(F,dim,target=(0,1,0))
                    if w:
                        got=dict(**w,method='full',fix=fix,pivot=pivot,choice=z0)
                        break
                if not got and pin==-1:
                    for fix in (2,0,1):
                        F=split4(R,fix)
                        w=paths(F,dim,target=(0,1,0))
                        if w:
                            got=dict(**w,method='split4',fix=fix,variant=0)
                            break
                R['p']=got
                print(pin,det,A[0],A[3],got['path']if got else 'fail',flush=True)
            if H:assert all(w or ok for v,w,ok in H)
        out.append(R)
    print(Counter(r['kind']for r in out))
    save('pinches',out)
if __name__=='__main__':
    guard(860)
    addpaths()
