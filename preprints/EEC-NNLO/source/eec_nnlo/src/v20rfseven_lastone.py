"""Resolve the nested 9,13 support with a measured-leaf share, one mask at a time."""
from v20rfseven_vector import *
from v20rfbeam_extra_axis import ratio as reparametrize
def run(cols=None):
    branch,name='native','e1_j9_13'
    nums,W=source(name,branch)
    Y={c:shuffled(trim(v))for c,v in W.items()}
    out=archive(branch);saved=archive('one_leaf')
    ids=[c for c in sorted(Y)if name+'.'+str(c)not in out and (cols is None or c in cols)]
    for mask in (9,13):
        key=(mask,)
        R=Chart((1,),key)
        active=[c for c in ids if str(mask)+'.'+str(c)not in saved]
        if not active:continue
        weights=[R.expression(trim(Y[c][key]))for c in active]
        cols0=set().union(*weights)
        E=[]
        for c,w in zip(active,weights):
            for h in cols0-w.keys():w[h]=Rat([])
            D,e,v=R.lean(w)
            if mask==13:D,e=reparametrize(D,e,v,0,8)
            E.append(e)
            if len(E)>1:assert D==D0
            D0=D
        order=paths(D,v)[0][1]if mask==9 else (4,3,8,0,1)
        print('work',mask,active,order,[len(t)for t in E],flush=True)
        proof=[check(D,e,order)for e in E]
        assert not any(p['bad']for p in proof),proof
        B=advance(D,E,order,5,True,limit=5)
        for c,t,p in zip(active,B,proof):
            saved[str(mask)+'.'+str(c)]=dict(b={str(i):str(r)for i,r in t.items()},
                audit=dict(K=key,method='share'if mask==13 else'star',order=order,**p))
        save('one_leaf',saved)
        print('mask',mask,active,'saved',flush=True)
    for c in ids:
        a=[saved[str(m)+'.'+str(c)]for m in (9,13)]
        V={int(j):sy.expand(sum(sy.sympify(t['b'].get(str(j),0))for t in a))for j in range(-7,1)}
        out[name+'.'+str(c)]=dict(name=name,c=c,counts=dict(nums[c]),audit=[t['audit']for t in a],b=V,rho_minus1={})
    save(branch,out)
if __name__=='__main__':
    from v20rfseven_guard import install
    install()
    run(list(map(int,sys.argv[1:]))or None)
