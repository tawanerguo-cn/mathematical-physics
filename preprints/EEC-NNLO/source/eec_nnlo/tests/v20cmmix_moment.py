"""C at three-body simplex, analytic insertions, and higher-dimensional pole relations."""
from v20cmmix_counter import *
from v20mixcounter import Kmom
def check(n=18,m=15):
    g=read(f'v20cmmix_four_{n}_32')
    s=read(f'v20cmmix_insert_{m}_32')
    l0,l1,l2=map(L,[0,1,2])
    p=l0[0];r=l0[1];h=l1[1]-l0[1]
    k=K(32)
    err=dict(tree=[p-(24*Z2-33),h-(54-48*Z3)],
             GF=np.array(g['GF'])[:,:2]-[[2*p,2*(r+h)-3*p],[2*p,2*(r+2*h)-3*p]],
             GA=np.array(g['GA'])[:,:2]-[[p,2*r-11*p/6],[p,2*r+h-11*p/6]],
             Sg=np.array(s['Sg'])[:2]-[1.5*p,3.5*r+h-4.5*p],
             K=k[0,:2]-[p,2*r])
    print({j:np.array(v).tolist()for j,v in err.items()})
    y=[]
    with mp.workdps(44):
        for x in [(.3,.2,.5),(.2,.05,.75),(.02,.001,.979),(.8,.19999,.00001)]:
            true=np.array(Kmom(*map(mp.mpf,x)),float)
            got=np.array([[float(np.asarray(q).flat[0])for q in row]for row in kmom(*[np.array([[v]],np.longdouble)for v in x])])
            y.append(float(np.max(abs(true-got)/(1+abs(true)))))
    print('Kmom errors',y)
    return dict(checks={j:np.asarray(v,float).tolist()for j,v in err.items()},local=y)
if __name__=='__main__':
    q=check()
    save('v20cmmix_moment_check',q)
