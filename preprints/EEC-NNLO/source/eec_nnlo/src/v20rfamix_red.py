"""Classify first order N=1 after the lifted integrations by parts."""
from v20rfamix_lift import *
from v20rfour import degree
from collections import Counter

def reduced(tag,V,c):
    R0=defaultdict(lambda:zero)
    for i in range(2):
        values=inv(i)
        for ax,cols in classify(tag,V,c,i):
            I0=tuple(k for h0,k in enumerate((7,13,15),5)if h0!=ax)
            J0=(7,)if tag=='J'and ax!=11 else ()
            case=0 if ax==8 else 1
            for h0,P in enumerate(cols):
                if not P:continue
                M=P.compose(*values)
                M*=mon((0,0,0,2-case-int(tag=='S'and ax!=3),
                        4*h0,1-h0,1-(1-i)*case,0,1-i*case))
                R0[I0,J0]+=M
    return R0

def convert(k,c,M):
    I,J0=k
    counts=Counter()
    metrics=Counter()
    for m,q in M.terms():
        xx,yy,rr,ss,ee,ll,gg,ff,kk,j,o=map(int,m)
        X0=xx-L,yy-L,rr-L,ss-L-2
        d0=ee-4,gg-1,ll-1,ff,kk-1
        assert degree(I,J0,X0)==-1,(k,c,X0,d0)
        p=tuple(h0 for h0,l0 in enumerate(d0)if l0<0)
        m3=X0[3]-sum(d0[t]for t in (1,3,4))
        if len(I)==3 and (1 in p or 4 in p):assert not J0 and m3>=0
        counts[p]+=1

        metrics['e']=min(metrics['e'],ee-4)
        metrics['l']=min(metrics['l'],ll-1)
        metrics['d13']=max(metrics['d13'],ff)
        metrics['m3']=min(metrics['m3'],m3)
        metrics['reg']=max(metrics['reg'],o)
        if 4 in p:
            metrics['bound']=min(metrics['bound'],X0[2]-d0[0]-d0[2]+1)
        yield c,j,X0,d0,int(q.p),int(q.q),o
    print(k,c,len(M),dict(metrics),dict(counts),flush=True)
def write(tag):
    J0=(7,)if tag=='J'else ()
    V=next(V for I,J1,ell,V in rows('special')if J1==J0)
    P=defaultdict(dict)
    for c in (0,1,2,4):
        for k,M in reduced(tag,V,c).items():
            if M:P[k][c]=M
    def groups():
        for k,X0 in sorted(P.items()):
            Y=[]
            for c,M in X0.items():Y.extend(convert(k,c,M))
            if Y:yield *k,1,Y
    save_lines(path(tag),groups())

if __name__=='__main__':
    import sys
    for tag in sys.argv[1:]or('S','J'):write(tag)
