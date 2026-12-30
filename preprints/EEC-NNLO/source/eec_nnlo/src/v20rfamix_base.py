"""N=1 descendants of 7,13,15^k. Files contain the v20rfour analytic row format."""
from v20rfour import (base_rows,ctx4,X4,a4,b,reg,zero4,one4,mass,B4,
    newton_data,rvalues,degree,results,save_lines,gzip,json,Counter,defaultdict)
from pathlib import Path

def branches():
    out=defaultdict(lambda:defaultdict(lambda:zero4))
    for j,I,J,P in base_rows(2):
        if I not in ((7,13,15),(7,13,15,15)):continue
        for c,V in newton_data(P).items():
            if j==2:
                out[I,J,1][c]+=V
            else:
                out[I,J,1][c]+=V*(2+3*b-reg)*(B4[0]+B4[1])
                out[I[:-1],J,2][c]+=V*(-6-8*b+2*reg)
                for h in J:
                    K=list(I);K.remove(h)
                    out[tuple(K),tuple(sorted(J+(h,))),1][c]-=V
    for (I,J,l),V in sorted(out.items()):
        data=list(rvalues(V,True))
        if not data:continue
        assert all(degree(I,J,X)==-l for c,j,X,D,n,d,o in data)
        yield I,J,l,data

def path(tag):return results/f'v20rfamix_{tag}.jsonl.gz'

def distribute():
    low=[];high=[];special=defaultdict(list)
    for I,J,l,V in branches():
        if I[:2]!=(7,13)or 15 not in I:
            low.append((I,J,l,V))
            continue
        T=[]
        for row in V:
            c,j,X,D,n,d,o=row
            if min(D[1],D[4])<0:
                m=X[3]-D[1]-D[3]-D[4]
                if m<0 or J==(7,):
                    assert I==(7,13,15)and l==1
                    assert (not J and m==-1)or(J==(7,)and m>=0)
                    special[J].append(row)
                    continue
            T.append(row)
        high.append((I,J,l,T))
    for tag,Y in (('direct',low),('plain',high),
                  ('special',[((7,13,15),J,1,T)for J,T in sorted(special.items())])):
        print(tag,[(I,J,l,len(T))for I,J,l,T in Y],flush=True)
        save_lines(path(tag),Y)
def rows(tag,analytic=True):
    with gzip.open(path(tag),'rt',encoding='utf8')as f:
        for line in f:
            I,J,l,T=json.loads(line)
            V=[(c,j,tuple(X),tuple(D),n,d,o)for c,j,X,D,n,d,o in T]
            if not analytic:V=[v[:6]for v in V if not v[6]]
            if V:yield tuple(I),tuple(J),l,V

def denominator(tag,b,reg=0):
    if tag in ('direct','plain'):return 1
    if tag=='S':return (1-b)*(1-2*b)*(1-3*b)*(1+2*b)*(5+7*b-2*reg)
    if tag=='J':return (1+2*b)*(3+2*b)*(3+2*b-2*reg)*(4+7*b-2*reg)*(5+7*b-2*reg)
    raise KeyError(tag)
if __name__=='__main__':distribute()
