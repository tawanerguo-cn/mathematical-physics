"""Verify denominator orders and angular log analyticity for the 36 primary cones."""
from v20ab_pptensor import charts,tables,ROOT
from v20ab_rrfan import factors,dot,order
from collections import Counter
import numpy as np,json

def bounds(kind,b,e,raw=None):
    Y,ch,u=factors(kind,tuple(b))
    X,t,s,r,h,W,A,B,a,q,m,_=[Y['external'+str(i)] for i in range(12)]
    au=u+A;bu=u+B
    m3=au;d3=h*a*au
    comp={'3':(r*A)**2/m3**2}
    high=h+r*(A+B+W);low=h+r*W;d4=h*high+r*W
    if kind=='PP':
        c=h*a*bu+h*q*au+r*r*m*W
        comp['6']=(r*B)**2/bu**2
        comp['36']=r*r*((h*m*t)**2+m*W*c)/c**2
    else:
        c=h*a*high+au*low+r*r*m*W
        y=B+W
        P=h*a*y+au*(h*y+r*W)
        comp['4']=(r*t)**2/high**2
        comp['34']=r*r*((h*m*y+W*au)**2+m*W*P+(r*m*W)**2)/c**2
    M=e['M']
    for key,f in comp.items():
        if not any(e['chi'][key]):continue
        assert all(f.val(v)==0 for v in M)
        for g in (f.num,f.den):
            assert any(all(dot(v,k)==order(g,v) for v in M) for k in g)
    atoms=dict(am=a,bm=q,au=au,bu=bu,c26=A*bu,c53=B*au,A=A,B=B,m=m,W=W,
               gram=t**2,y=B+W,d4=d4)
    extra=dict(J3161=c,J3141=c,S3=au,S6=bu,S4=high,
               J3142=c**2/(m3+c*high/d4),J3241=c**2/(high+c*m3/d3))
    pre=t**5*X**2/h
    meta,data=tables()
    side=['PP','PG','GP'].index(kind)
    out={}
    for key,rec in meta.items():
        lab,src=key.split('_')
        if (src=='pp')!=(side==0):continue
        p=data[src+lab+str(side)+str(b[1])][:,:3].copy()
        if b[2]:p[:,2]=rec['nl']-p[:,2]
        if raw is None:vals=(p@np.array(M).T).min(0)
        else:
            v=np.asarray([a for a,c in raw[src+lab]],np.int64)
            vals=[np.min(v@np.array([k.val(j) for k in (A,B,m,W,r,h)])) for j in M]
        def val(m,c):
            raw=sum(atoms[k].val(m) for k in rec['fs'])
            return int(c)+pre.val(m)+sum(m)-1-raw-(extra[lab].val(m) if lab in extra else 0)
        out[lab]=[val(m,c) for m,c in zip(M,vals)]
    return out
def run():
    rows=[]
    hits=Counter()
    for k,b,e in charts():
        d=bounds(k,b,e)
        for g,m,i in zip(e['mass'],e['M'],range(3)):
            q=min(v[i] for v in d.values())
            if q<0:hits[k,g,q]+=1
        rows.append(dict(kind=k,bits=b,**e,orders=d))
    print(hits)
    (ROOT/'results/v20ab_pporders.json').write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':run()
