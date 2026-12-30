"""Checkpointed two-triangle reduction of the high-rank box."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20rfp68 import *
from v20rfp68_box import Triangle
from v20r00_chart import reduce1,pos,order,prod


choices=((0,2,3,1,4),(4,0,1,2,3))


def subfile(c,n,side,one=False,ext='json',i=1):
    tag='single'if one else 'double'
    if i==0:tag+='_easy'
    return dest/f'68_{tag}_{c}_{n}_{side}.{ext}'


def paths(D,side):
    K=frozenset(k for k in D if len(k)>1)
    path=choices[side]
    for j in path:
        K=reduce1(K,j)
        assert K is not None
        if len(K)>2:assert pos(K),[str(k)for k in K]
    assert not K
    return path


def plan(i,j):
    if i==1:
        W=Triangle(j)
        return W,paths(W.D,j)
    opt=[]
    for v in range(3):
        W=Triangle(j,v,easy=True)
        K=frozenset(k for k in W.D if len(k)>1)
        t=order(K,tuple(range(5)))
        if t:
            seq,co=t
            opt.append((prod(co),v,seq))
    cost,v,seq=min(opt)
    return Triangle(j,v,easy=True),seq


def descend(V,i):
    """As in reduce0, but consume the input and immediately join the two faces."""
    answer={}
    shift=(-1,-1)+(0,)*11
    while V:
        a=max(V)
        lo,u=V.pop(a)
        if not u:continue
        q=p.plus(lo,shift)
        terms=[]
        deriv=p.zero0
        for h,sg,w in p.faces(N):
            if h in (i,4-i):
                bnd=u.subs({str(p.u[h]):0})
                if bnd:
                    v=(q,sg*w*bnd)
                    terms.append(v if h==i else flip(v))
            deriv+=sg*w*u.derivative(8+h)
        del u
        if terms:
            m,t=p.normalize(terms)
            if t:
                m,t=p.compress(m,t)
                if t:answer[i,a-1]=(m,t)
        if deriv:
            z=(q,deriv)
            V[a-1]=p.normalize([V.pop(a-1),z])if a-1 in V else z
        status('descend',a,i,sum(len(h)for _,h in answer.values()))
    return answer


def triangle(c,n,one=False,prep=False,i=1):
    refpath=dest/f'68_{c}_{n}_{i}.json'
    if one and not refpath.exists():
        C=p.reduce0(N,p.parent(N,raw(c,n),n),i)
        piv,path=plans[i][-2:]
        D,A=p.packface(N,E,i,C,piv)
        del C;gc.collect()
        assert all(a or h>0 for r,a,h in audit(D,A,list(path),False))
        os.environ['RMV_FOLD']='0'
        os.environ['RMV_HORNER']='0'
        v,P=p.push(D,A,path)
        save(refpath,[v,P])
        del D,A;cacheclear();gc.collect()
    t1=[subfile(c,n,j,one,i=i)for j in range(2)]
    tiles=[subfile(c,n,j,one,'gz',i)for j in range(2)]
    keep=[j for j in range(2)if not t1[j].exists()and not tiles[j].exists()]
    if keep:
        status('prepare',c,n,one,keep)
        T=raw(c,n)
        V=p.parent(N,T,n)
        del T;gc.collect()
        if one:C=p.reduce0(N,V,i)
        elif c==1 and n==0:
            p.angular.cache_clear()
            C=descend(V,i)
        else:C=paired(p.reduce0(N,V),i)
        del V;gc.collect()
        for j in keep:
            W,path=plan(i,j)
            U=W.pack(C,i,j)
            if U:
                rays=audit(W.D,U,list(path),False)
                bad=[(r,a,h)for r,a,h in rays if not a and h<=0]
                assert not bad,bad
                status('tile',c,n,j,len(U),len(rays))
                store(tiles[j],U)
            else:save(t1[j],[{},[]])
            del U,W;gc.collect()
        del C;gc.collect()
    if prep:return
    for j in range(2):
        if t1[j].exists():continue
        A=restore(tiles[j])
        W,path=plan(i,j)
        os.environ['RMV_FOLD']='0'
        os.environ['RMV_HORNER']='1'
        status('integrate',c,n,j,path,len(A))
        val,H=p.push(W.D,A,path)
        save(t1[j],[val,H])
        del W,A;cacheclear();gc.collect()
        status('done',c,n,j,val)
    ans=defaultdict(int);prof=[]
    for f in t1:
        val,T=read(f)
        for h,q in val.items():ans[int(h)]+=s.sympify(q)
        prof.append(T)
    ans={str(h):str(u)for h,q in ans.items()if(u:=s.expand(q))}
    f=refpath if one else checkpt(c,n,i)
    if f.exists():
        ref=read(f)[0]
        for h in set(ans)|set(ref):
            assert not s.expand(s.sympify(ref.get(h,0))-s.sympify(ans.get(h,0))),(ref,ans)
        status('equal to six-axis integral',c,n,ans)
        if one:
            save(results/f'v20rfp68_face{i}_check.json',
                 dict(column=c,n=n,face=i,six_axis=ref,five_axis=[read(t)[0]for t in t1],
                      orders=[plan(i,j)[1]for j in range(2)],difference={k:'0'for k in ref}))
    else:
        assert not one
        save(f,[ans,dict(orders=[plan(i,j)[1]for j in range(2)],profiles=prof)])
        status('joined',c,n,ans)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':triangle(0,-1,True)
        elif arg=='easycheck':triangle(0,-1,True,i=0)
        else:
            prep=arg.startswith('pack')
            c,n,*pair=map(int,(arg[4:]if prep else arg).split(','))
            triangle(c,n,False,prep,*pair)
