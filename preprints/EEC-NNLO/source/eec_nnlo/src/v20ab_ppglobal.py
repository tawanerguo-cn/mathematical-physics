"""Raw homogeneous support proof for the primary pair at every open angle."""
from v20ab_pporders import *
from v20ab_fastpp_build import extract
from flint import fmpz_mpoly_ctx
import math
def cancel(raw):
    C=fmpz_mpoly_ctx.get(('z','T','H'))
    z,T,H=C.gens()
    e=1-z;K=1+T
    for tau,s0 in [(T,1),(1,T)]:
        p=(tau*K*e,tau*(K-z*tau),s0*K*e,z*tau**2,1,H)
        def term(tag,n):
            vals=raw['pg'+tag]
            assert min(v[1]+v[3] for v,_ in vals)==n
            return sum(c*math.prod(u**i for u,i in zip(p,v)) for v,c in vals if v[1]+v[3]==n)
        assert not term('L53',2)+term('L54',0)*e**3*K**5*s0*tau**2*((K-z*tau)*H+e*tau)**2
def run():
    raw={k:v for k,f,v in extract()}
    cancel(raw)
    data=[]
    for j,(k,b,e) in enumerate(charts()):
        d=bounds(k,b,e,raw)
        for i,m in enumerate(e['M']):
            neg=[a for a,v in d.items() if v[i]<0]
            assert min(v[i] for v in d.values())>=-1
            if neg and not e['mass'][i]:assert k=='GP' and m==[1,0,0] and set(neg)=={'L53','L54'}
        data.append(dict(kind=k,bits=b,**e,orders=d))
    (ROOT/'results/v20ab_ppglobal.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
    print('primary global',len(data),'charts, both GP residues cancel')
    return data
if __name__=='__main__':run()
