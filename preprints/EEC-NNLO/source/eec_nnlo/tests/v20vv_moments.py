"""An independent balanced hypergeometric projection of the Fff moments.

The epsilon expansion precedes the regulator finite part. The two endpoint
series here use z and 1-z directly, without the VV conformal map or the
five-letter differential equations.
"""
from math import factorial
from pathlib import Path
import json
from flint import arb,arb_poly,arb_series,ctx
import sympy as sy
import ibp_de
import v20vv as vv

def _pairs(side,N):
    """Returns the two beta-weighted Gauss functions as [k][log][order in epsilon]."""
    e = arb_series([0,1],prec=3)
    A = 1-2*e
    z2,z3 = arb(2).zeta(),arb(3).zeta()
    if not side:
        pairs = []
        for k in (0,1):
            coeff = [1+4*e+(16-4*z2)*e*e]
            for n in range(N):
                coeff.append(coeff[-1]*(n+k-2*e)*(n+A)/((n+1)*(n+2*A)))
            pairs.append([coeff])
    else:
        # B(A,A) 2F1(A,A;2A;1-s), the logarithmic continuation at c=a+b.
        H = [[],[]]
        v = 1+0*e
        for n in range(N+1):
            H[0].append(v*(4*z2*e+8*z3*e*e))
            H[1].append(-v)
            v = v*((n+A)/(n+1))**2
            z2 -= arb(1)/(n+1)**2
            z3 -= arb(1)/(n+1)**3
        # At s=0 the k=0 integral is 1/A. Its derivative is 2 eps (H1-H0)/(1-s).
        G = [[1/A],[0*e]]
        sums = [0*e,0*e]
        for n in range(1,N+1):
            for k in (1,0):
                sums[k] += H[k][n-1]-G[k][n-1]
                G[k].append((2*e*sums[k]-(G[1][n] if k==0 else 0))/n)
        pairs = [G,H]
    return [[[arb_poly([c[j] for c in seq]) for j in range(3)] for seq in pair] for pair in pairs]

def _combine(side,N):
    z,e = ibp_de.z,ibp_de.e
    matrix = ibp_de.three()['pair_coeff']
    G = _pairs(side,N)
    R = [[arb_poly() for j in range(3)] for k in range(2)]
    for kind in (0,1):
        P = sy.cancel((matrix[0,kind]+2*matrix[1,kind])*(1-z)*z**4)
        if side:
            P = P.subs(z,1-z)
        P = P.series(e,0,3).removeO().expand()
        for j in range(3):
            q = sy.Poly(P.coeff(e,j),z)
            f = arb_poly([arb(str(x)) for x in reversed(q.all_coeffs())])
            for k,ls in enumerate(G[kind]):
                for l in range(3-j):
                    R[k][j+l] += f*ls[l]
    L = arb_poly([0]+[arb(1)/i for i in range(1,N+1)])
    # exp(gamma eps)/Gamma(1-eps) * (1-x)^(-eps)
    M = [arb_poly([1]),L,L*L*arb('0.5')-arb.pi()**2/12]
    out = [arb_poly() for _ in range(4)]
    for k,row in enumerate(R):
        for j,c in enumerate(row):
            for r in range(3-j):
                h = 2-j-r
                out[k+h] += c*M[r]*(arb((-1)**h)/factorial(h))
    return [p.truncate(N+1)*(arb(4)/9) for p in out]

def _int_half(n,k):
    L = -arb(2).log()
    a = n+1
    if not a:
        return L**(k+1)/(k+1)
    val = L**k/a
    for j in range(1,k+1):
        val += arb((-1)**j*factorial(k))*L**(k-j)/(factorial(k-j)*a**(j+1))
    return val*arb((1,-a))

def Fff(N):
    old = ctx.cap
    try:
        ctx.cap = 3
        ans = dict(M0=arb(0),M1=arb(0),C=arb(0))
        for side in (0,1):
            P = _combine(side,N)
            for name,i,j,c in [('M0',0,1,1),('M1',1,0,1),('C',1,1,6)]:
                m,d = (1-j,4-i) if side else (4-i,1-j)
                from math import comb
                W = arb_poly([1] if not d else [comb(h+d-1,h) for h in range(N+1)])
                for k,p in enumerate(P):
                    g = p*W
                    ans[name] += c*sum(g[n]*_int_half(n-m,k) for n in range(N+1))
        return ans
    finally:
        ctx.cap = old

def read(name):
    return json.loads((vv.ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))

def check():
    table = read('v20vv_moments')
    values = table['moments']
    low,high = Fff(136),Fff(190)
    qq,gg = read('amplitude_qqg_contact'),read('moments_ggg')
    refs = dict(Sqqg=(arb(qq['inclusive']['decimal']),arb(qq['self']['decimal']),arb(qq['zz']['decimal'])),
                Sggg=(arb(gg['inclusive']['decimal']),arb(gg['self_contact']['decimal']),arb(read('moments_ggg_z1mz')['decimal'])))
    gaps = {}
    for name in high:
        r = values[name]['split']
        g = {'Fff':abs(arb(r['Fff']).mid()-high[name].mid()),'Gauss_136_190':abs(high[name].mid()-low[name].mid())}
        for label,(inc,self_,zz) in refs.items():
            v = dict(M0=inc/2-self_,M1=inc/2,C=6*zz)[name]
            g[label] = abs(v-arb(r[label]).mid())
        gaps[name] = {key:x.str(10) for key,x in g.items()}
        print(name,gaps[name],flush=True)
        assert all(x<arb('1e-20') for x in g.values())
        assert arb(r['Fff']).contains(high[name].mid())
    points = {}
    for side,key,z in [('0','0.5','64/289'),('1','0.5','576/625'),('0','1','16/25'),('1','1','16/25')]:
        raw = vv.enclose(z,digits=16)[-1]
        got = table['endpoints'][side]['values'][key]['vector']
        assert all(x.overlaps(arb(y)) for x,y in zip(raw,got))
        points[side+','+key] = dict(z=z,max_abs_mid_gap=max(abs(x.mid()-arb(y).mid()) for x,y in zip(raw,got)).str(9))
    for side,entry in table['endpoints'].items():
        for w,coeff in entry['weights'].items():
            assert coeff['apparent_power_poles_contain_zero'],(side,w,coeff['max_apparent_power_pole'])
    return dict(Fff_190={key:v.str(56) for key,v in high.items()},abs_deviations=gaps,angle_cross_checks=points)

if __name__=='__main__':
    with ctx.workdps(70):
        report = check()
        (vv.ROOT/'results'/'v20vv_moment_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
