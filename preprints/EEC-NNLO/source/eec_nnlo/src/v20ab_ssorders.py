"""Explicit integer valuations of projected SS scalar functions including Jacobians."""
from v20ab_fastss import tables,charts,ROOT
from v20ab_sspoly import standard,Weight
from collections import Counter
import numpy as np,json
def support(high,bits):
    one=Weight(((0,)*4,))
    g,j,T,L=[Weight((k,)) for k in standard(4)]
    b,c=bits
    t,s=(one,T) if b else (T,one)
    l,h=(one,L) if c else (L,one)
    a=g+j
    E=t*g+h*(one if high else g*s+j)
    V=t*(g+j)+l if high else t+l
    Md=t*(g+j+l) if high else t
    Me=t+h
    co=Md**2+h*t*Md+h*s*t*a if high else Md*Me
    den=dict(t=t,d=one,E=E,V=V,k=one,l=l,
             a=one if high else a,b=a if high else one,md=Md/t,me=Me)
    extra=dict(J4161=co,S4=Me**5,S6=Md**7)
    return den,extra,t**3*g
def orders(high,bits,e):
    meta,tab=tables(high)
    den,extra,pre=support(high,bits)
    M=e['M']
    out={}
    for k,info in meta.items():
        p=tab[k+str(bits[0])+str(bits[1])]
        q=p[:,:4].astype(np.int64)
        exp=(q@np.array(M).T).min(0)
        vals=[]
        for m,t in zip(M,exp):
            loss=sum(den[n].val(m)*v for n,v in info['den'].items())
            if k in extra:loss+=extra[k].val(m)
            vals.append(int(t)+sum(m)-1+pre.val(m)-loss)
        out[k]=vals
    return out
def audit():
    data={}
    for hi in [False,True]:
        raw=[]
        hits=Counter()
        for b,e in charts(hi):
            p=orders(hi,b,e)
            for i,r in enumerate(e['M']):
                for k,v in p.items():
                    if v[i]<0:hits[r,v[i]]+=1
            raw.append(dict(bits=b,**e,orders=p))
        print('high',hi,len(raw),hits)
        data['high' if hi else 'low']=raw
    (ROOT/'results/v20ab_ssorders.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':audit()
