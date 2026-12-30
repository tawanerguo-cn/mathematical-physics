"""Remove x3^-1 on the 012,023,0123 terms with a pole attached to leg 3."""
from v20endFAang import groups,Q,results
from collections import defaultdict
import json

def iedge(D):
    return tuple(i for i,d in enumerate(D)if d<0)

def split60(color=4):
    first=defaultdict(list)
    extra=defaultdict(Q)
    keep=[]
    for c,j,X,D,num,den in groups()[60][-1]:
        if c!=color:continue
        m=X[3]-D[1]-D[3]-D[4]
        if min(D[1],D[4])>=0 or m>=0:
            keep.append((c,j,X,D,num,den))
            continue
        assert m==-1
        first[iedge(D)].append((j,tuple(X),tuple(D),Q(num,den),60))
        for i in range(3):
            x=list(X)
            d=list(D)
            x[3]+=1
            x[i]+=1
            d[(1,3,4)[i]]+=1
            extra[j,tuple(x),tuple(d)]+=Q(num,den)
    return first,keep,[(color,j,x,d,int(z.p),int(z.q)) for (j,x,d),z in sorted(extra.items()) if z]

def solve(color=4):
    from v20treecalc import evaltree
    from v20star import Star
    from v20fraction import FractionChart
    first,keep,extra=split60(color)
    out=[]
    print('split',len(keep),len(extra),[(p,len(data))for p,data in first.items()],flush=True)
    for p,data in first.items():
        kind=FractionChart if 4 in p and p!=(4,) else Star
        v=evaltree(((13,15,15),p,()),color,show=True,data=data,kind=kind)
        print(p,v['b'],flush=True)
        out.append(v)
        (results/f'v20endFAsplit_{color}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':solve()
