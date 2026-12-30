"""The high-r SS correction at all angles. Second independent spin projection."""
from v20ab_ssbasis import *
from v20ab_ssorders import support,charts
import numpy as np
def longitudinal():
    d1=A*(a+b)-2*u*H;d2=B*(a+b)-2*u*(1-a)
    h=[F.make(1),d1*d1/(4*u*D),d1*d2/(4*u*D),d2*d2/(4*u*D)]
    cols=rows('q',True,True)
    p={n:sum(c.get(n,F())*w for c,w in zip(cols,h)) for n in cols[0]}
    p=stabilize('qs',p)
    b0=sum(q*w for q,w in zip(ker.born(S,A,B,u),h))
    p={k:f*S*(1-x)/2 for k,f in p.items()}
    p['const']-=(-2*(1-x)+(1-x)**2/2)/x*b0
    return extract(p)
def verify():
    data=longitudinal()
    out=[]
    for hi in (False,True):
        for i in range(2):
            for j in range(2):
                b=(i,j)
                den,extra,pre=support(hi,b)
                raw={}
                for key,(poly,count,Q) in data.items():
                    v=poly.compose(g,1-r if hi else r,1-t if i else t,1-l if j else l)
                    raw[key]=np.array([a for a,c in v.terms()],np.int32)
                for bb,e in charts(hi):
                    if bb!=b:continue
                    M=e['M']
                    orders={}
                    for key,(_,count,Q) in data.items():
                        p=raw[key]
                        vals=(p@np.array(M).T).min(0)
                        loss=lambda m:sum(den[n].val(m)*u for n,u in count.items())+(extra[key].val(m) if key in extra else 0)
                        orders[key]=[int(v)+sum(m)-1+pre.val(m)-loss(m) for v,m in zip(vals,M)]
                        assert all(v>=0 or (m==(0,0,0,1) and v==-1 and b[1]==0) for v,m in zip(orders[key],M))
                    out.append(dict(high=hi,bits=b,M=M,orders=orders))
    print('all-angle SS',len(out))
    (ROOT/'results/v20ab_sslong.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':verify()
