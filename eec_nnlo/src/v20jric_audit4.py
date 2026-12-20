"""Fourth-order Mellin face audit, A3_RV. Directly on the original positive forms."""
from v20a3 import *
from v20kernel import routes
from v20mfan import base
from v20sector import Pull,bits
from itertools import combinations
from collections import Counter,defaultdict
def todo(c=0):
    for i,(e,M,row)in enumerate(routes('RV')):
        if not any(t[4]==c for t in row):continue
        ids=candidate('RV',i)
        if not ids:continue
        v=np.array(directions('RV')[i][2],dtype=np.int64)
        yield i,e,M,ids,v
def scan(c=0):
    L=Counter();H=Counter();E=Counter()
    for i,e,M,I,V in todo(c):
        a,s=degrees('RV')[i]
        q=np.nonzero(np.array(a)<=2*V[:,1])[0]
        p=np.nonzero(np.array(a)<2*V[:,1])[0]
        T=Pull(V,base('RV',e,M))
        mask=sum(1<<int(k)for k in q);mpow=sum(1<<int(k)for k in p)
        for j in I:
            upper=max(((m&mask).bit_count()-1,(m&mpow).bit_count())for m in T.maximal if (m>>j)&1)
            L[upper]+=1
            if upper[0]<4:continue
            cn=set()
            for m in T.maximal:
                if m&(1<<j):
                    cn.add(m&mask)
            H[V.shape[1],upper[0]]+=1
            E[upper[0]]+=sum((m.bit_count()>=5)for m in cn)
    print('bounds',L,H,E,flush=True)
if __name__=='__main__':scan()
