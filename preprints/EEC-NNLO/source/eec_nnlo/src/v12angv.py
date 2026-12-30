"""Integrate the Laurent poles over the complete detector-energy interval."""
from v12ang import *
def integrate(z,n,m):
    x,g=gauss(n,0,1)
    # shifted Legendre moments of ln x
    moments=np.array([-1]+[(-1)**(k+1)/(k*(k+1)) for k in range(1,n)])
    gl=g*(np.polynomial.legendre.legvander(2*x-1,n-1)@(moments*np.arange(1,2*n,2)))
    out=np.zeros((2,6))
    for t,w,wl in zip(x,g,gl):
        d=.5*t**3
        for v in [d,1-d]:
            a,b=bywall(z,v,m)[:2]
            out[0]+=w*a*1.5*t*t
            out[1]+=(w*(b-6*np.log(t)*a)+wl*6*a)*1.5*t*t
    print(z,n,m,out,flush=True)
    return out.tolist()
if __name__=='__main__':
    data=[]
    for z in [.95,.9,.99]:
        rows=[integrate(z,n,m) for n,m in [(18,16),(30,24),(44,30)]]
        data.append(dict(z=z,grids=rows))
        (root/'results/v12angv.json').write_text(json.dumps(dict(columns=cols,T=[lo,hi],orders=[[18,16],[30,24],[44,30]],rows=data),indent=1)+'\n')
