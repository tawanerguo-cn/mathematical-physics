"""Track colliding roots in the remaining S-pole sector."""
from v20endFApoles import *
def original(case):
    F=alphabet(case)
    x,P,y,a,A,c,B,t,h,s,U,Z=F[:12]
    return getset(F[:15]+F[16:]+(x*a*h+P*s*U,))
def track(case,path):
    K=original(case)
    for j in path:
        terms={}
        def note(p,t):
            for k in getset([p]):terms.setdefault(k,[]).append(t)
        for k in K:
            if deg(k)[j]==0:note(pp(k),('passive',pp(k)))
            else:
                a,b=split(k,j)
                for f in (a,b):note(f,(pp(k),))
        for k,h in combinations(K,2):
            if deg(k)[j]!=1 or deg(h)[j]!=1:continue
            a,b=split(k,j)
            c,d=split(h,j)
            note(a*d-b*c,(pp(k),pp(h)))
        K=set(terms)
    return terms
if __name__=='__main__':
    for case in range(2):
        path=(5,3,0)
        D=track(case,path)
        print(case)
        for k,w in D.items():
            if deg(k)[1]>1:print(pp(k),w)
        print('s,b')
        print([(str(pp(k)),deg(k)[0])for k in track(case,(5,3))])
