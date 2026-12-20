"""Bare same-component five-leg RR tables using two Laurent circles."""
import time,json
from collections import defaultdict
from v20cl import C,ctx,read,raw,results
angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter']
configs=[(18,'.023',84),(24,'.015',118)]
def circle(T,n,r,N,which=angles,evaluate=raw):
    ctx.prec=280
    ans=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:[C(0)]*7)))
    start=time.time()
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp() if j not in (0,n//2) else C(r)*(1 if j==0 else -1)
        a=1 if j in (0,n//2)else 2
        val=evaluate(b,T,which,N)
        for e,S in val.items():
            key=','.join(map(str,e))
            for z,D in S.items():
                for c,v in D.items():
                    assert v.is_finite(),(b,e,z,c)
                    for l in range(7):
                        u=(a*v*b**(6-l)).real.mid()/n
                        for k in [key,'sum']:ans[k][z][c][l]+=u
        print(n,j,round(time.time()-start,2),flush=True)
    return ans

def dump(t):
    return {e:{z:{c:[u.real.mid().str(23,radius=False)for u in L]for c,L in D.items()}for z,D in S.items()}for e,S in t.items()}

def run():
    T=read()
    lo,hi=[circle(T,*cfg)for cfg in configs]
    err={e:max(float(abs(v-u)/(1+abs(u))) for z,D in S.items()for c,L in D.items()for v,u in zip(lo[e][z][c],L))for e,S in hi.items()}
    data=dump(hi);total=data.pop('sum')
    print(err,total['0.5'],total['C_parameter'])
    obj=dict(scope='Born bare RR, 6/630 unpinched shapes, measured within 2+3. b=-epsilon. No other cuts included.',records=sum(map(len,T.values())),configs=configs,powers=list(range(-6,1)),scaled=err,values=total,shapes=data)
    (results/'v20cl_answer.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
