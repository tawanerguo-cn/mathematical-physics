"""Independent 4D-tree, boundary, pole and detector-energy checks."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,permutations,product
from math import prod
from v20four_cert import powers4,masks
from v20purefour import root,exe,inputs,build,parts,poles,json,np,subprocess
from v4b_codegen import regular
from mpmath import mp

edges=list(combinations(range(4),2))
orders=((0,1,2,3,4,5),(5,1,3,2,4,0),(1,0,2,3,5,4),
        (4,0,3,2,5,1),(2,0,1,4,5,3),(3,0,4,1,5,2))


def reference(raw,s):
    def mass(m):return sum(v for (i,j),v in zip(edges,s) if (m>>i)&(m>>j)&1)
    def polynomial(terms):
        return sum(a*prod(x**p for x,p in zip(s,U)if p)for U,a in terms)
    return sum(Fraction(4**d,128)*polynomial(t)/prod(mass(u) for u in U)
               for tag,d,U,t in raw if tag==0)


def local():
    raw=json.loads((root/'data'/'v4b_tree.json').read_text(encoding='utf8'))['rows']
    args=[];expected=[]
    for v in [(5,2,4,7,3,6),(41,33,15,19,26,6),(3,2,11,1,24,7)]:
        s=[Fraction(x,sum(v))for x in v]
        for perm in permutations(range(4)):
            point=[s[edges.index(tuple(sorted((perm[i],perm[j]))))] for i,j in edges]
            args.append(' '.join(str(float(t))for t in point))
            expected.append(float(reference(raw,point)))
    payload='\n'.join(args)+'\n'
    answer=subprocess.check_output([str(exe),'local'],input=payload.encode(),cwd=root)
    val=np.fromstring(answer.decode(),sep=' ')
    assert len(val)==len(expected)
    err=float(np.max(abs(val-expected)/(1+np.abs(expected))))
    assert err<2.e-12,err
    return dict(kinematic_points=3,permutations=24,maximum_scaled_error=err)


def certificate():
    num=regular()[0][0]
    den=[5,6,9,10,13,13,14,14]
    supp=np.array([tuple(int(a)for a in h)+(0,)*4 for h,c in num.terms()])-np.array([den.count(m)for m in masks])
    total=0;faces=Counter();bound=Counter()
    for sector,rev,j in product(range(6),range(2),range(3)):
        outer=sector==5
        if outer and j==1:continue
        a,e,_=powers4(int(sector>=4),rev,outer,j)
        for o in orders:
            y=e[list(o)]
            z=np.array([np.min([k for k,t in zip(y,masks)if t&m==t],0) for m in masks])
            ex=(supp@z+a).min(axis=0)
            assert ex[0]>=1 and min(ex)>=0
            for k in (0,1):
                total+=len(supp)
                alpha=y[1:5].sum(axis=0)+(k-2)*y[0]
                qa,gg=o[0],o[5]
                line=5 if sector>=4 else (3 if rev else 1)
                x=0 if outer else (2*k if qa in (1,3,5)else 4)
                v=2*k-4 if line==qa else (0 if line==gg else 2)
                r=k if qa in (0,3,4)else 2
                pred=((0 if outer else x+2*r,v+2*r,r)if j==0 else
                      (x+2*r,v,v+2*r)if j==1 else (x,v,(v if outer else x)+2*r))
                assert tuple(alpha[1:])==pred
                assert max(map(abs,pred))<=12
                for t,logaxis,pole in [(1,j==2 and not outer,x==4),(2,j>0,v==2)]:
                    if not logaxis:continue
                    assert (ex[t]==0)==pole,(sector,rev,j,o,k,ex,alpha)
                    if not pole:assert ex[t]>=2
                    faces[str((t,int(ex[t]),int(alpha[t])))]+=1
                bound[min(pred),max(pred)]+=1
    return dict(monomials=len(supp),checks=total,log_axes=faces,
                rate_range=[min(t[0]for t in bound),max(t[1]for t in bound)])


def pole_check(z):
    """Reintegrate the three-body tree with beta/hypergeometric moments."""
    with mp.workdps(38):
        t=mp.mpf(z)
        def moment(i,j,l):
            a=3+i+j
            b=3+i+l
            return t**i*(1-t)**j*mp.beta(a,b)*mp.hyp2f1(a,a,a+b,t)
        def tree(nu,k):
            total=mp.zero
            for p,w in [((1,-1,-1),2),((0,1,-1),1),((0,-1,1),1)]:
                q=tuple(c+u*nu for c,u in zip(p,(k,1,1)))
                total+=w*sum(moment(*(q[i:]+q[:i]))for i in range(3))
            return total/2
        T=tree(mp.zero,0)
        worst=mp.zero
        for k,exact in enumerate(poles(z)):
            predicted=(2*T,2*mp.diff(lambda n:tree(n,k),0)-3*T)
            for num,ref in zip(predicted,exact):
                worst=max(worst,abs(num-mp.mpf(str(ref)))/(1+abs(num)))
        assert worst<mp.mpf('1e-30'),(z,worst)
        return float(worst)


def test():
    if not exe.exists() or any((root/'src'/k).stat().st_mtime>exe.stat().st_mtime for k in inputs):build()
    record=dict(local=local(),certificate=certificate())
    record['mellin_cardinal_scaled']=float(subprocess.check_output([str(exe),'moments'],cwd=root))
    assert record['mellin_cardinal_scaled']<1.e-10
    print(record,flush=True)
    grid=json.loads((root/'results'/'v20purefour.json').read_text(encoding='utf8'))
    record['three_body_beta_scaled']={z:pole_check(z)for z in grid['points']}
    tests={}
    for z,point in grid['points'].items():
        expected=np.array(poles(z),dtype=float)
        ref=np.array(point['estimates'][-1]['series'])
        delta=float(np.max(abs(ref[:,:2]-expected)/(1+abs(expected))))
        assert delta<1.e-6,(z,delta)
        tests[z]=delta
    record['pole_relative_to_one_plus_abs']=tests
    old=np.array(grid['points']['0.5']['estimates'][-1]['series'])
    for label,n,m,tol in [('alternate_energy',26,3,1.e-6),('alternate_energy_high',30,2,1.e-7)]:
        q=parts(.5,n,m,1,1.e-14,True)
        v=q.sum(axis=1)
        err=abs(v-old)/(1+abs(old))
        print('energy ratio',v,err,flush=True)
        assert err.max()<tol
        record[label]=dict(n=n,mapping=m,z=.5,tiny=1.e-14,pairs=q.tolist(),series=v.tolist(),scaled=err.tolist())
    (root/'results'/'v20purefour_check.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':test()
