"""Prove the support bounds before any angular shift by enumerating
the finite vector-current input. Integer shifts cannot weaken these bounds.
"""
from collections import defaultdict
import json
from v20rfour import base_rows
from v20rftwin import groups,results

def scan():
    tab=defaultdict(list)
    for j,I,J,T in base_rows():
        if I not in groups:continue
        k=I.count(15)
        for c,b,X,D,n,d in T:
            a,f,i,h,l=D
            z=k-1-sum(D)
            m=(1+X[0]-z-a-f,1+X[1]-z-i-h,X[2]-a-i-l,X[3]-f-h-l)
            tab[j,k,J].append((a,f,i,h,l,a+f,i+h,z,z+3-j,*m,m[2]+m[3]))
    labels=['a','f','i','h','l','a+f','i+h','z','z+3-j','m0','m1','m2','m3','m2+m3']
    info=[]
    for (j,k,J),rows in sorted(tab.items(),reverse=True):
        lo,hi=[[fn(t)for t in zip(*rows)]for fn in (min,max)]
        info.append(dict(j=j,k=k,J=J,count=len(rows),minimum=lo,maximum=hi))
        print(j,k,J,len(rows),lo,hi[-1])
    D=dict(labels=labels,groups=info,count=sum(len(T)for T in tab.values()))
    (results/'v20rftwin_support.json').write_text(json.dumps(D,indent=1)+'\n',encoding='utf-8')
    return D
if __name__=='__main__':scan()
