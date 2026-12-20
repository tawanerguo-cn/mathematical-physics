"""Independent finite-angle transforms and checks of the post-integration tables."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen_z import *
def verify():
    rows=json.loads(source8.read_text(encoding='utf8'))['tables']
    check=[];total=0;ctx.cap=14
    for row in rows:
        i,c=row['i'],row['col'];k=row['shift']
        A,B=operator(row)
        n=sy.Symbol('n')
        q=sum(sy.Rational(str(t))*n**int(v)for (v,w),t in A.terms()if not w)
        assert all(not (r.is_integer and r>=8) for r in sy.real_roots(q))
        if i==625:
            # Algebraically independent reduction of the same group by 3 Euler Betas.
            w=json.loads((results/'v20rhardgen625.json').read_text(encoding='utf8'))['factors'][2]
            def f(key):
                z=sy.Symbol('b')
                p=sy.Poly(sy.sympify(w[key].replace('^','**'),locals={'N':n,'b':z}),n,z)
                return S.from_dict({k:Q(str(v))for k,v in p.terms()})
            x0,y0=f('numerator'),f('denominator')
            assert x0*decode(row['den'])==y0*decode(row['num'])
        cap=7;lam=Series([3-k,2],prec=cap);J=Series([3,4],prec=cap)
        known=[plain(row,j,cap)for j in range(34)]
        digest=sha256();direct=0
        for h,v in enumerate(angle_core(row,160,cap)):
            digest.update(str(v).encode())
            if h>18 and h not in (25,33):continue
            w=Series([1],prec=cap)
            for j in range(h):w*=(lam+j)/(lam+J+j)
            # Original Pfaff-convolution matrix (without the universal (1-z)^b).
            g=Series([],prec=cap)
            for j in range(h,-1,-1):
                g+=w*known[j]
                w*=(lam+j-1)/(h+1-j)
            assert all(v[l]==g[l]for l in range(cap)),(i,c,h,v,g)
            direct+=1
        total+=direct*cap
        check.append(dict(id=i,c=c,diagonal_b0=str(sy.factor(q)),degrees=[int(A.degrees()[0]),int(B.degrees()[0])],
                          direct=direct,through=160,sha256=digest.hexdigest()))
        print(i,c,direct,flush=True)
    result=dict(source_sha256=sha(source8),coefficient_checks=total,rows=check)
    save(results/'v20rhardgen_z.json',result)
if __name__=='__main__':verify()
