from v20rpair_euler import *
def perm(L,perm):
    from v20rpair import relabel,plus
    X={}
    for ex,w in L.items():
        d=list(ex);d[2]=-sum(d)-4
        o=[d[relabel(i,perm)]for i in range(16)];o[2]=0
        plus(X,tuple(o),w)
    return X
def check():
    from itertools import permutations
    L=load(2)[0,False]
    F=None;count=0
    for p in permutations(range(3)):
        V=perm(L,p+(3,))
        R0=reduce(V,False)
        if F is None:F=R0
        diff={k:s.expand(x-F[k])for k,x in R0.items()if s.expand(x-F[k])}
        assert not diff,(p,diff)
        count+=1
    return count
if __name__=='__main__':print('energy permutations',check())
