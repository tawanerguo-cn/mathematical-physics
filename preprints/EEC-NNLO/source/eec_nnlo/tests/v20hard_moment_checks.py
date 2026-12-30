"""Independent C moment, analytical Fff and singlet moments, and endpoint angle checks."""
import json
from hashlib import sha256
from flint import arb,ctx
import sympy as sp
import ibp_de
import v20hard as hard

def tree():
    """Finite parts of the four-dimensional tree using Mellin/Beta functions."""
    z = ibp_de.z
    m = ibp_de.three()['pair_coeff'].subs(ibp_de.e,0)
    r,l = (1-z)*(m[0,0]+2*m[1,0]),-(1-z)*(m[0,1]+2*m[1,1])/z
    r,l = map(lambda q:sp.cancel(q).expand(),(r,l))
    H = sp.harmonic
    def logint(n):
        # FP int_0^1 z^(n+eta-1) log(1-z) dz
        if n>0:
            return -H(n)/n
        if not n:
            return -sp.zeta(2)
        return H(-n-1)/(-n)-1/sp.Integer(n)**2
    M0 = M1 = C = 0
    for j in range(-5,3):
        a,b = r.coeff(z,j),l.coeff(z,j)
        n = j+1
        M0 += (a/n if n else 0)+b*logint(n)
        C += 6*((a/(n+1) if n!=-1 else 0)+b*logint(n+1))
        # FP_lambda FP_eta B(n+1+eta,lambda), and its lambda derivative.
        t = n+1
        if t>0:
            M1 += -a*H(t-1)+b*(H(t-1)**2+H(t-1,2))/2
        else:
            M1 += -a*H(-t)+b*((H(-t)**2-3*H(-t,2))/2-sp.zeta(2))
    assert (M0,M1,C)==(sp.Rational(23,48),sp.pi**2/6+sp.Rational(11,4),4*sp.pi**2-33)
    return dict(M0=M0,M1=M1,C=C)

def read(name):
    return json.loads((hard.ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))

def check():
    data = read('v20hard_moments')
    assert data['gpl_sha256']==sha256(hard.TABLE.read_bytes()).hexdigest()
    C = read('v20hard_c')
    vals = data['moments']
    # 40 significant digits in the independent expression table. The angular
    # series balls can be narrower than the printed decimals.
    cdev,rounded = {},{}
    for col,v,mid in zip(hard.COLORS,vals['C']['vector'],vals['C']['midpoints'],strict=True):
        q = arb(C['decimal'][col])
        assert arb(v).overlaps(q+arb(0,'1e-36'))
        assert arb(v).contains(arb(mid))
        cdev[col] = abs(arb(mid)-q).str(8)
        rounded[col] = abs(arb(v).mid()-q.mid()).str(8)
    tree_values = tree()
    qq,gg = read('amplitude_qqg_contact'),read('moments_ggg')
    moments = {}
    for name,coef in tree_values.items():
        fff = coef*(sp.Rational(680,81)-8*sp.pi**2/27)
        ref = dict(Fff=arb(str(fff.evalf(60))))
        for label,(inc,sf,zz) in dict(Sqqg=(qq['inclusive'],qq['self'],qq['zz']),
                                     Sggg=(gg['inclusive'],gg['self_contact'],read('moments_ggg_z1mz'))).items():
            ref[label] = dict(M0=arb(inc['decimal'])/2-arb(sf['decimal']),
                              M1=arb(inc['decimal'])/2,C=6*arb(zz['decimal']))[name]
        dev = {}
        for label,x in ref.items():
            got = arb(vals[name]['split'][label])
            assert got.overlaps(x+arb(0,'1e-36'))
            dev[label] = abs(got.mid()-x.mid()).str(8)
        moments[name] = dict(tree=str(coef),Fff=str(fff),abs_gap=dev)
    points,cache = {},{}
    for side,key,z in [('0','0.5','64/289'),('1','0.5','576/625'),('0','1','16/25'),('1','1','16/25')]:
        if z not in cache:
            cache[z] = hard.enclose(z,digits=18)
        full = cache[z]
        edge = list(map(arb,data['endpoints'][side]['values'][key]['vector']))
        assert all(x.overlaps(y) for x,y in zip(edge,full,strict=True))
        points[side+','+key] = dict(z=z,max_abs_gap=max(abs(x.mid()-y.mid()) for x,y in zip(edge,full)).str(8))
    return dict(C_independent_abs_gap=cdev,C_rounded_ball_abs_gap=rounded,
                analytic_moments=moments,angle_cross_checks=points)

if __name__=='__main__':
    with ctx.workdps(75):
        report = check()
    print(report)
    (hard.ROOT/'results/v20hard_moment_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
