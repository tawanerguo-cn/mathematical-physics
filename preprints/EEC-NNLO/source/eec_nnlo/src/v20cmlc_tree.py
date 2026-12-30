"""Three-body Gauss hypergeometric evaluation independent of the energy chambers."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_soft import *
@lru_cache(None)
def F(p,q,r):
    if p>q:return F(q,p,r)
    return mp.beta(q+1,r+1)*mp.beta(p+1,q+r+1)*mp.hyp3f2(1,q+1,q+r+1,q+r+2,p+q+r+2,1)
def I(p,q,r):
    return (F(p,q,r)+F(q,r,p)+F(r,p,q))/2
def three(b,i,j,k):
    p,q,r=b*(1+i),b*(1+j),b*(k-1)
    return 6*(2*I(p,q,r+2)+I(p+2,q,r+1)+I(p,q+2,r+1))
def check():
    comp=[]
    with mp.workdps(25):
        for z,i,j,k in [('.043',0,0,0),('.043',2,2,-2),('.043',2,-2,2)]:
            a=three(mp.mpf(z),i,j,k)
            b=sum((v*np.exp(float(z)*((i+1)*p+(j+1)*q+(k-1)*r))).sum()for v,p,q,r in hard(80))
            err=float(abs(a-float(b)))
            print(z,i,j,k,a,b,err,flush=True)
            comp.append(dict(nu=z,i=i,j=j,k=k,analytic=mp.nstr(a,23),grid=float(b),absolute=err))
    assert max(row['absolute']for row in comp)<1e-11
    aux=joint(72,84)
    ref=load('v20cmlc_soft')['grids'][-1]
    dif=(np.array(aux['sum'])-ref['sum']).tolist()
    print('soft',dif,flush=True)
    save('tree',dict(chamber_n=80,comparison=comp,additional_joint=aux,difference=dif))
if __name__=='__main__':check()

