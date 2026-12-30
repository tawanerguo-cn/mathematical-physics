"""Support-preserving phase change and extreme complementary component checks."""
from v20mixreal import *
from scipy.special import roots_legendre
def test(z,i,rng,n=88):
    g,h=roots_legendre(n)
    grid=np.linspace(0,1,65)
    for _ in range(220):
        v=rng.uniform(.04,.96,7)
        def eval0(t,mode=0):
            w=np.tile(v,(len(t),1));w[:,5]=t
            a=point(z,i,w,long=True,mode=mode)
            return a[:,0,None]*np.column_stack([a[:,1]**k for k in range(3)])
        flag=eval0(grid)[:,0]!=0
        if flag.sum()<3 or flag.sum()>61:continue
        bounds=[0.]
        for k in np.flatnonzero(flag[1:]!=flag[:-1]):
            x,y=grid[k:k+2]
            for _ in range(49):
                u=(x+y)/2
                if (eval0([u])[0,0]!=0)==flag[k]:x=u
                else:y=u
            bounds.append((x+y)/2)
        bounds.append(1.)
        x=sum(h@eval0((l+r)/2+(r-l)*g/2)*(r-l)/2 for l,r in zip(bounds,bounds[1:]))
        y=h@eval0((1+g)/2,32)/2
        return float(np.max(abs(x-y)/(1+abs(x))))
    return None
def run():
    out={};rng=np.random.default_rng(9900)
    for z in [.1,.5,.9]:
        vals={i:test(z,i,rng)for i in [0,1,2,3,4,7,10,11]}
        print(z,vals,flush=True)
        out[z]=vals

    x=qmc.Sobol(7,seed=18123).random_base2(17)[50421:50422]
    x[:,4]=1-x[:,4]**3
    a,b=[evaluate(.5,11,x,mode=27,power=2.5,long=t)[0]for t in [False,True]]
    assert np.isfinite(a).all() and np.max(abs(a-b)/(1+abs(b)))<1e-9
    return dict(phase=out,w_near_zero=dict(double=a.tolist(),extended=b.tolist()))
if __name__=='__main__':
    out=run()
    (ROOT/'results/v20mixnine_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
