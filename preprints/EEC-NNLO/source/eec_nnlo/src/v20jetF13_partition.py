"""Non-overlapping 0-based D-index assignments for FAf, I=(13,15^(n-1))."""
from v20jetF13 import *

def category(J,P):
    if P not in [(),(0,),(1,),(2,),(3,),(4,),(0,3),(1,2)]:return 'adjacent'
    if 7 in J or 14 in J:return 'wshift'
    if (5 in J and P in ((1,),(4,))) or (12 in J and P==(1,)):return 'xshift'
    return 'orth' if P in [(),(4,)] else 'shared'

def rows():
    for I,J,P in series():
        if I not in ([13,15],[13,15,15]):continue
        for c,k,X,D,a,q in P:
            if c!=4:continue
            p=tuple(i for i,power in enumerate(D) if power<0)
            yield category(J,p),tuple(I),p,tuple(J),k,tuple(X),tuple(D),Q(a,q)

def partition():
    T=Counter()
    K=Counter()
    Z=Counter()
    for cat,I,p,J,k,X,D,v in rows():
        T[cat]+=1
        K[cat,I,p,J]+=1
        if cat=='shared':
            x,d=oriented((),X,D)
            Z[cat,len(I)-3-sum(d),d[0],d[3]]+=1
        if cat=='orth':Z[cat,len(I)-3-sum(D),D[-1]]+=1
    V=[dict(I=I,p=P,J=J,count=a,category=cat,owner='uvmaster' if cat in ('shared','orth') else 'root')
       for (cat,I,P,J),a in sorted(K.items())]
    print(T,Z)
    data=dict(color='FAf',index_order=['02','03','12','13','23'],total=sum(T.values()),counts=T,rows=V)
    (results/'v20jetF13_partition.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    return data

if __name__=='__main__':partition()
