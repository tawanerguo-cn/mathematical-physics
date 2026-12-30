"""Pure-glue color scan. Source ids and sign use exactly the v20jetsch convention."""
from v20jbeam3_exact import *
names=['FFF','FFA','FAA']
def source(col=None,p0=None):
    for c in range(3) if col is None else [col]:
        for (I,p,J),v in cases(c).items():
            if I not in ((7,15),(7,15,15)) or p not in ((0,2),(0,2,3),(0,1,2)):continue
            if p0 is not None and p!=p0:continue
            idx,={w[-1]for w in v}
            yield c,idx,I,p,J,v

def direct(col):
    T={(I,p,J):q for c,i,I,p,J,q in source(col,(0,2,3))}
    V=mid(T)
    F=final_system()
    t=reduce_y(V,F)
    rows=[[*k,list(map(str,v))]for k,v in sorted(t.items())]
    (results/f'v20jbeam3_rows_{names[col]}.json').write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf8')
    print(names[col],len(rows),flush=True)
    return t

if __name__=='__main__':
    for i in range(3):direct(i)
