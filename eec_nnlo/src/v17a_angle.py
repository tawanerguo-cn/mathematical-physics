"""Pointwise open-angle column for scheme transfer only."""
from v17a import *
from v15a import ANG
def angles(x):
    a,b,c,e=x.T
    k=a*a
    y=np.sin(pi*b/2)**2;l=np.cos(pi*b/2)**2
    u=(1-k)*y;v=(1-k)*l
    R=(1+sqrt(1+4*y*l*u*v/k))/2
    m2=(k*R+l*u*v)/(u+k)
    n1=(k*R+y*u*v)/(v+k)
    m1=l*l*u*v/m2;n2=y*y*u*v/n1
    alpha=m1/(k+u);beta=n2/(k+v)
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+2.5+v/2
    A=2*k/u/v+u/v+v/u
    t=e;T=1-e
    jac=2*a*(1-k)*pi*sqrt(y*l)
    out=np.zeros((len(ANG),2,2))
    for it,z in enumerate(ANG):
        r=T+(1-z)*t
        a0,b0,c0=z*t*T/r,t*(1-z)/r,T
        w=jac*(t*T/r)**3/2/(t*T)
        for H,U,V in [(a0,b0,c0),(b0,c0,a0),(c0,a0,b0)]:
            C,B=boost(k,u,v,alpha,beta,U/(U+V),V/(U+V),H,c)
            trees=np.stack([D*(H*H+V*V+2*U)/(H*V),A*(U*U+V*V+2*H)/(U*V)])
            out[it]+=(trees*w)@np.stack([C,B],axis=1)
    return out
def replica(pair):
    seed,power=pair
    g=qmc.Sobol(4,bits=52,seed=seed)
    x=g.random_base2(power)
    y=sum(angles(u) for u in np.array_split(x,2**max(0,power-14)))/len(x)
    assert np.isfinite(y).all()
    return y
if __name__=='__main__':
    from multiprocessing import Pool
    count=20;power=16
    with Pool(2) as p:
        data=p.map(replica,[(seed,power) for seed in range(17100,17100+count)])
    x=np.array(data)
    c=x.mean(0);se=x.std(0,ddof=1)/sqrt(count)
    ref=np.array(json.loads((ROOT/'results/v15a.json').read_text())['high']['DA'])[:,1:].T
    diff=(c[:,:,0]-ref)/(1+np.abs(ref))
    print('max scaled',abs(diff).max(),'max sigma',abs((c[:,:,0]-ref)/se[:,:,0]).max())
    print('boost',c[:,:,1],se[:,:,1])
    obj=dict(scope='boost plus log, pointwise z, D/A columns before assembly',count=count,power=power,first_seed=17100,z=list(ANG),mean=c.tolist(),se=se.tolist(),data=x.tolist(),scaled_log_diff=diff.tolist())
    (ROOT/'results/v17a_angle.json').write_text(json.dumps(obj,indent=1)+'\n')
