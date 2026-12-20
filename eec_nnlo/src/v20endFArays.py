"""Check possible unshifted faces directly in the original Schwinger form."""
from v20rayaudit import Set,audit,exact,initial,cases
from v20endFAJ7tree import changed
from v20jetsch import summands
from collections import Counter

def rays(key,data):
    I,p,J=key
    order=[0,1,3]+list(range(4,4+len(set(I)-{15})))+[7+i for i in p]
    D={k:exact(t)for k,t in initial(*key).items()}
    Q=changed(summands,cases=lambda c:{key:data})(*key,order,4)
    T=Set(D).input(*key,order,4,q=Q)
    V=audit(D,T,order,show=False)
    return len(V),[(r,n,m)for r,n,m in V if n==0 and m<=0]

def run():
    from v20jetdbl_over import read
    for name,X in (('raw',cases(4)),('Gram',read())):
        for k,V in sorted(X.items()):
            if name=='raw' and V[0][-1] not in (60,61,62,63,108,109,110):continue
            if 15 not in k[0]:continue
            n,Y=rays(k,V)
            print(name,V[0][-1],k,len(V),n,len(Y),Y,flush=True)
if __name__=='__main__':run()
