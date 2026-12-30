"""Offline validation of the EEC NLO implementation.
Run python tests/test_nlo.py for quick checks or add --report for full results.
"""
import json
from pathlib import Path
import sys
from mpmath import mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import nlo

POINTS=("0.01","0.05","0.1","0.25","0.5","0.75","0.9","0.95","0.99")


def cmom_analytic():
    # arXiv:2009.00281v3, Appendix B. Shares EEC input with nlo.components.
    p, t = mp.pi**2, mp.zeta(3)
    return (-mp.mpf(8947)/224+101*p/24+2*p**2/15-201*t/7,
            -mp.mpf(209821)/840+247*p/18-8*p**2/15+7057*t/35,
            mp.mpf(18759)/140-7*p-2728*t/35)


def cmom_tanh_sinh(N):
    # z = logistic(pi*sinh(u)). No endpoint expansion used here.
    with mp.workdps(70):
        partial=[[] for _ in range(3)]
        for j in range(-4*N,4*N+1):
            u=mp.mpf(j)/N
            z=1/(1+mp.exp(-mp.pi*mp.sinh(u)))
            w=6*(z*(1-z))**2*mp.pi*mp.cosh(u)/N
            with mp.workdps(44):
                b=nlo.components(z)
            for v,lst in zip(b,partial):
                lst.append(w*v)
        return tuple(mp.fsum(v) for v in partial)


def test_centrepiece():
    with mp.workdps(36):
        refs=map(mp.mpf, ("-1.4487534763541538","38.704612918149247","-15.081314635803475"))
        x=nlo.components("0.5")
        assert all(abs(a-b)<mp.mpf("1e-15") for a,b in zip(x,refs))
        assert x[2]==nlo.nf("0.5")
        assert abs(nlo.B("0.5")-mp.mpf("101.9718411508447"))<mp.mpf("1e-13")


def test_endpoints():
    with mp.workdps(48):
        for side in (0,1):
            for c in (4,7):
                x=mp.mpf(10)**(-c)
                z = [x,1-x][side]
                obs=nlo.components(z)+(nlo.identical(z),)
                pred=nlo.endpoint(x,side,4-side)+(nlo.endpoint(x,side,4-side,qq=True),)
                assert max(abs(a-b) for a,b in zip(obs,pred)) < 100000*x**(5-side)


def test_domain():
    for z in (0,1,-1,2):
        try:
            nlo.components(z)
        except ValueError:
            continue
        raise AssertionError(z)


def report():
    def fmt(x): return mp.nstr(x,40)
    def fmtv(t): return [fmt(x) for x in t]
    res={"source":"arXiv:1801.03219v2 ancillary file","order":["CF^2","CF*CA","CF*TF*nf"],
         "measure":"dz, sigma0, alpha_s/(2pi) squared, mu=Q", "finite_angle":[],
         "precisions_dps":[30,60],"endpoint":[]}
    with mp.workdps(60):
        for z in POINTS:
            with mp.workdps(30):
                lo=nlo.components(z)
            hi=nlo.components(z)
            err=[abs(x-y) for x,y in zip(lo,hi)]
            assert max(e/abs(h) for e,h in zip(err,hi)) < mp.mpf("1e-28")
            res["finite_angle"].append(dict(z=z,values=fmtv(hi),difference_abs=fmtv(err),
                                        B_Nc3_nf5=fmt(nlo.B(z)),Bqq=fmt(nlo.identical(z))))
        for side in (0,1):
            for j in (3,5,7):
                x=mp.mpf(10)**(-j)
                z = [x,1-x][side]
                vals=nlo.components(z)
                for order in (-1,0,4-side):
                    pred=nlo.endpoint(x,side,order)
                    d=tuple(abs(v-p) for v,p in zip(vals,pred))
                    assert max(d)<mp.mpf("1e5")*x**(order+1)
                    res["endpoint"].append(dict(side=side,distance=fmt(x),order=order,abs_remainder=fmtv(d)))
        ref=cmom_analytic()
        q16,q32 = cmom_tanh_sinh(16),cmom_tanh_sinh(32)
        delta = tuple(abs(x-y) for x,y in zip(q32,ref))
        total=mp.mpf(4)/3*(mp.mpf(4)/3*q32[0]+3*q32[1]+mp.mpf("2.5")*q32[2])
        print("C-parameter moments",fmtv(q32),fmt(total),"errors",fmtv(delta))
        assert max(delta)<mp.mpf("1e-27")
        res["C_parameter"]=dict(reference="arXiv:2009.00281v3 Appendix B (same EEC input), table 1 (MC)",
                                integral="6*integral z*(1-z)*B(z) dz",analytic=fmtv(ref),
                                step_1_16=fmtv(q16),step_1_32=fmtv(q32),abs_error_1_32=fmtv(delta),
                                Nc3_nf5=fmt(total),MC="172.834",MC_stat="0.005",
                                MC_minus_analytic=fmt(mp.mpf("172.834")-total))
    (ROOT/"results/nlo.json").write_text(json.dumps(res,indent=2,ensure_ascii=False)+"\n")


if __name__=="__main__":
    test_centrepiece()
    test_endpoints()
    test_domain()
    print("NLO quick checks passed.")
    if "--report" in sys.argv:
        report()
