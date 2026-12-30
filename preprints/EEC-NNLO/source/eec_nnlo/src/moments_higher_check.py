"""Convert the moments of z**n * C_ev into GPL constants and physical coefficients."""
from moments_gpl import reduce,gens,a,root
from moments_exact import at_one
import sympy as s
import json
def extract(n):
    data=json.loads((root/f'data/moments_higher{n}_1d.json').read_text())
    d={v.name:v for v in (*gens,a)}
    out=[]
    for row in data:
        c,g=reduce(s.sympify(row,locals=d))
        print('boundary',c,'words',len(g),flush=True)
        print(g,flush=True)
        out.append([str(c),[[list(w),str(v)] for w,v in sorted(g.items())]])
    (root/f'data/moments_higher{n}_gpl.json').write_text(json.dumps(out,indent=2))
def evaluate(n):
    data=json.loads((root/f'data/moments_higher{n}_gpl.json').read_text())
    raw=[]
    for c,g in data:
        v=s.sympify(c)+sum(s.Rational(f)*at_one(tuple(w)) for w,f in g)
        raw.append(s.expand(v))
    R,J,T=raw
    sec=[R,s.Rational(2,3)*(J-5*R/3),s.Rational(4,9)*(2*T-10*J/3+(s.Rational(25,9)-s.pi**2/3)*R)]
    pp=json.loads((root/'results/ibp_moments.json').read_text())
    first=[s.sympify(pp[f'6z^(1+{n})(1-z)*{p}']['exact']) for p in ['Q0','B_pp','C_pp']]
    allc=[s.expand(u+v) for u,v in zip(sec,first)]
    from moments import open_fp,CF,F
    for j in [1,2]:
        low=(open_fp(j,n+1)-open_fp(j,n+2))*6
        assert s.expand(low).coeff(CF).coeff(F,j-1)==allc[j-1]
    print(allc,[x.evalf(27) for x in allc])
    results=dict(raw=raw,PS_SS=list(map(s.expand,sec)),PP=first,total=allc)
    (root/f'results/moments_higher{n}.json').write_text(json.dumps({k:[dict(exact=str(q),decimal=str(q.evalf(50))) for q in z] for k,z in results.items()},indent=2))
if __name__=="__main__":
    import sys
    n=int(sys.argv[1])
    extract(n)
    evaluate(n)
