"""Formal matching, Laurent identities and the independent EERAD3 four-leg kernel."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from mpmath import mp
import sympy as sp
from flint import ctx
import v20hardff as ff

def symbolic():
    b,Z = sp.symbols('b Z2')
    d,c = sp.Rational(2,3),sp.Rational(5,3)
    def keep(t):
        return sp.series(t,b,0,3).removeO().expand()
    def B(v):
        return (1-Z*v**2)/(1+2*v)
    def L(j):
        return keep(B(j*b)*(1-(1+j*b)/((1+b)*(3+2*j*b))))
    k = 1-Z*b**2/2
    f = keep((1+Z*b**2/2)*3*(1+b)*B(b)/(3+2*b))
    timelike = keep(f*(1-3*Z*b**2))
    proj_rv = keep(d*k*timelike*L(3))
    proj_uv = keep(-2*d*k*L(2))
    proj = sp.expand(proj_rv+proj_uv)
    data = ff.read('v20virt')['terms']
    for key in ('rr3','soft','overlap'):
        assert all(t[5]=='0' for t in data[key])
    for key in ('collinear','rv3'):
        assert sp.expand(proj*b**2-sum(sp.sympify(t[5])*b**j for j,t in enumerate(data[key])))==0
    avg1 = -sp.Rational(13,6)
    avg2 = sp.Rational(80,9)-2*Z
    # Derive the two logs at fixed P(x) independently from 3 B(3+b,1+b).
    gen = keep(3*B(b)*(1+b)*(2+b)/((2+2*b)*(3+2*b)))
    assert gen.coeff(b,1)==avg1 and 2*gen.coeff(b,2)==avg2
    cut = sp.expand(avg2/2-c*avg1)
    h3 = sp.expand(2*d*d*(c**2/2-Z+cut))
    assert sp.expand(proj+d**2-h3*b**2)==0
    A,A1,A2,L0,L1,M = sp.symbols('A A1 A2 L M1 M')
    tree = A+b*A1+b**2*A2
    def spectral(t):
        return tree+(L0+b*L1)*t+(M-Z*A)*t**2
    # All three polynomials below are b^2 times the corresponding bare or UV block.
    uv = keep(-2*d*d*f*spectral(b))
    rv = keep(d*d*f**2*spectral(2*b))
    vv = d*d*tree
    three = keep(vv+proj*tree)
    four = keep(uv+rv-proj*tree)
    assert sp.expand(three-h3*A*b*b)==0
    assert sp.expand(four-2*d*d*(M-c*L0-cut*A)*b*b)==0
    assert sp.expand(three+four-vv-uv-rv)==0
    return {label:str(x) for label,x in dict(k=k,L2=L(2),L3=L(3),f=f,K=timelike,
           project_RV=proj_rv,project_UV=proj_uv,project=proj,mean_logX=avg1,mean_logX2=avg2,
           cutoff_average=cut,b2_RV=rv,b2_UV=uv,b2_VV=vv,H3=h3*A,H4=sp.expand(four/b**2),H5=0).items()}

def all_angle():
    """The two residues sum to the tree before numerical evaluation."""
    z,l = sp.symbols('z lt')
    pp = ff.read('ibp_pp')['Q0']
    A = sum(sp.sympify(k)*sp.sympify(v) for k,v in pp.items())
    coeff = {}
    for w,j,h,k,(num,den) in ff.PS[0]:
        assert not (j or h or k)
        def polynomial(row):
            assert all(m%2==0 for m,_,_ in row)
            return sum(sp.Rational(a,b)*(1-1/z)**(m//2) for m,a,b in row)
        coeff[tuple(w)] = polynomial(num)/polynomial(den)
    assert set(coeff)=={(),(-1,),(1,)} and coeff[(-1,)]==coeff[(1,)]
    # G(-1;x)+G(1;x) = log(1-x^2) = -log(1-z).
    A += coeff[()]-l*coeff[(1,)]
    tree = 3*(2*z-3)*(3*z-2)/(2*z**4)-(2*z-3)*(2*z**2-6*z+3)*l/z**5
    assert sp.cancel(A*(1-z)-tree)==0
    q = ff.distribution()
    prev = ff.read('nf2_distribution')['Born_at_Q']
    limits = ff.read('nf2_limits')['sum']
    L = sp.Symbol('L')
    for name,key in [('small','z0_LP'),('back','z1_LP')]:
        t = sum(a*L**i for i,a in enumerate(q[name]['total']))
        assert sp.expand(t-sp.sympify(limits[key]))==0
        assert all(sp.expand(sp.sympify(x)-y)==0 for x,y in zip(prev[name],q[name]['total'],strict=True))
    for name in ('total','v0','v1'):
        assert sp.expand(q[name]-sp.sympify(prev[name]))==0
    return dict(tree_residue='exact',distribution=q)

def local():
    """Compare the independent spin trace against all six assignments in v20virt."""
    import v20virt_check as v
    def trace(s):
        a,b,c,d,e,u = s
        A,B = d+e+u,b+c+u
        X,Y = b-c,d-e
        h = (A*B-u)*(1/A**2+1/B**2)
        tree = (h+(2*(2+u)*a+X**2+Y**2)/(A*B)-(X/B-Y/A)**2/u)/(2*u)
        return tree,4*tree*(mp.log(u)-mp.mpf(5)/3)/3
    def summed(s):
        g = v.full(s)
        t = mp.zero
        for i,j in combinations(range(4),2):
            k,l = (h for h in range(4) if h not in (i,j))
            t += trace([g[i][j],g[i][k],g[i][l],g[j][k],g[j][l],g[k][l]])[1]
        return t
    ev = []
    for x,u in (('.43','.09'),('.17','.006'),('.61','.28')):
        ev.extend(v.coll_events(v.samples(),mp.mpf(x),mp.mpf(u)))
    data = v.run(ev,verbose=True)
    assert len(data)==7*len(ev)
    gaps = []
    for i,s in enumerate(ev):
        rows = data[7*i:7*i+7]
        tree,q = trace(s)
        expected = [tree,q,tree,q,summed(s)]
        observed = [rows[0][2],rows[2][5],rows[3][2],rows[5][5],rows[6][5]]
        assert not rows[1][5] and not rows[4][5]
        gaps.append(max(abs(y-x)/(1+abs(x)) for x,y in zip(expected,observed)))
    assert max(gaps)<mp.mpf('1e-28')
    return dict(samples=len(ev),max_scaled=mp.nstr(max(gaps),12),
                program_sha256=sha256((v.work/'quad.exe').read_bytes()).hexdigest())

def poles():
    rows = ff.read('v20hardff_raw')['points']
    gaps = {}
    d = mp.mpf(2)/3
    for z,row in rows.items():
        data = ff.enclose(z,18,True)['channels']
        err = []
        for i in range(3):
            # VV_-1 = d^2 A1 in b, while B=d(L-cA).
            a,b = [mp.mpf(data[q][i].mid()) for q in ('A','B')]
            v1 = mp.mpf(row['three_VV'][i][1])
            target = [d*d*a,v1+2*d*b,-2*d*d*a,-2*v1-2*d*b]
            actual = row['bare_RV'][i][:2]+row['four_UV'][i][:2]
            err.append(max(abs(x-mp.mpf(y)) for x,y in zip(target,actual)))
        gaps[z] = mp.nstr(max(err),12)
    assert max(map(mp.mpf,gaps.values()))<mp.mpf('1e-7')
    return gaps

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--with-quad',action='store_true',help='also use build/v20virt/quad.exe')
    args = parser.parse_args()
    with ctx.workdps(65),mp.workdps(60):
        result = dict(symbolic=symbolic(),raw_RV_UV_pole_max_abs=poles(),all_angle=all_angle())
        if args.with_quad:
            result['local']=local()
        print(result)
        target = 'v20hardff_check.json' if args.with_quad else 'v20hardff_algebra.json'
        (ff.ROOT/'results'/target).write_text(json.dumps(result,indent=2,default=str)+'\n',encoding='utf-8')
