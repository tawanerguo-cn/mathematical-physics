"""Longitudinal projected currents, Mellin IBP, direct quadrature, HPL and moment checks."""
from pathlib import Path
import json,sys,csv,subprocess,tempfile,unittest
import numpy as np
from mpmath import mp
import sympy as sy
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import longps
from longps_generate import rational,bind
from longps_moment import moment
from singlet_eik import ETA,_boost,dot
from singlet_eik_tree import GAMMA
report={}

def scalar(t,z,r,lam):
    A=1-t
    U=z*t*A/(1-z*t)
    W=t-U+A*r/(1-z*t)
    u=A*r*lam
    m=U+lam*(W-U)
    delta=m**2-4*U*(W-r)*lam*(1-lam)
    D=mp.sqrt(delta)
    P=2*r*U+u
    Q=r*(2-lam)
    Y=A*(Q-1)
    F=m/A+A/D-u/A**2-u*m/D**3+2*(1+u)/A*((1-A+u)/D-1)
    G=mp.mpf(3)/4*(A/D+m/A-u*(1/A**2+m/D**3)+
       (2*(2+u)*((1-A+u)/D-1)+P**2/D-2*P+m+Y**2/D)/A-
       (m*P**2/D**3-2*P*Q/D+Q**2)/u)
    return 3*F-2*G

def trace(t,z,r,lam,n=384):
    # In recoil system q-p1-p3, draw p4 at angle lam wrt p3.
    A=1-t;y=A*r/(1-z*t)
    p1=np.array([1.,0,0,1.])*t/2
    p3=np.array([1.,2*np.sqrt(z*(1-z)),0,1-2*z])*y/2
    P=np.array([1.,0,0,0])-p1-p3
    M=np.sqrt(dot(P,P));n0=P[1:]/np.linalg.norm(P[1:])
    c=P[0]/M;s=np.linalg.norm(P[1:])/M
    p3star=_boost(p3,c,-s,n0)
    axis=p3star[1:]/p3star[0]
    b=np.array([0.,1.,0.]);v=np.cross(axis,b)
    phi=2*np.pi*(np.arange(n)+.5)/n
    directions=axis*(1-2*lam)+2*np.sqrt(lam*(1-lam))*(np.outer(np.cos(phi),b)+np.outer(np.sin(phi),v))
    p4=_boost(M*np.column_stack([np.ones(n),directions])/2,c,s,n0)
    p2=P-p4;k=p3+p4;d=p3-p4
    u=dot(k,k);B=dot(p1+k,p1+k)
    assert np.max(abs(u-A*r*lam))<1e-12
    def slash(x):
        return ((x*ETA)@GAMMA.reshape((4,16))).reshape(x.shape[:-1]+(4,4))
    # Direct d_mu J^mu coupling, no use of F or of transverse projector.
    V=(slash(d)@slash(p1+k))[:,None]@GAMMA[None]/B[:,None,None,None]
    V-=GAMMA[None]@(slash(p2+k)@slash(d))[:,None]/A
    bar=GAMMA[0]@V.conj().swapaxes(-1,-2)@GAMMA[0]
    W=slash(p1)@V@slash(p2)[:,None]
    H=-np.einsum('nmij,nmji,m->n',W,bar,ETA).real/8
    return float(np.mean(3*H/u))

def moments_numeric(m,p):
    x,w=mp.gauss_quadrature(m,'legendre')
    totals=[[mp.zero]*4 for _ in range(2)]
    for xi,wi in zip(x,w):
        t=(1+xi)/2
        u=t**p/2
        for z in (u,1-u):
            values=longps.components(z,digits=35)
            for j in range(4):
                for k,v in enumerate(values):totals[k][j]+=v*3*wi*p*u/t*z**(1+j)*(1-z)
    return totals

def hpl(z):
    import ps_hpl as base
    rows=json.loads((ROOT/'results/longps_hpl.json').read_text())
    words=sorted({tuple(w[j:]) for row in rows for w,*_ in row for j in range(len(w)+1)},key=len)
    ev=bind(base.evaluate,H=rows+[[]],words=words)
    comp=bind(base.components,evaluate=ev)
    a,b,_=comp(z,digits=34)
    return a,b*3/2

def quadrature():
    vals=(ROOT/'data/nine_z.txt').read_text().split()
    data={}
    with tempfile.TemporaryDirectory() as tmp:
        code=ROOT/'src/longps_direct.cpp'
        exe=Path(tmp)/'longps'
        subprocess.run(['g++','-O3','-std=c++17',str(code),'-o',str(exe)],check=True)
        for order in (26,48,84):
            table=subprocess.run([str(exe),str(order)],input='\n'.join(vals)+'\n',capture_output=True,text=True,check=True).stdout
            rows=list(csv.DictReader(table.splitlines()))
            assert len(rows)==len(vals)
            data[order]=[[mp.mpf(q['residue']),mp.mpf(q['finite'])] for q in rows]
    return data

class LongitudinalPS(unittest.TestCase):
    def test_trace(self):
        rows=[]
        for point in [(.3,.5,.6,.4),(.22,.17,.27,.2),(.83,.86,.31,.89),(.91,.58,.08,.64)]:
            value=trace(*point)
            with mp.workdps(40):
                expected=scalar(*map(mp.mpf,point))
                err=float(abs(value/expected-1))
                self.assertLess(err,5e-11)
                rows.append(dict(t_z_r_lambda=point,trace=value,scalar=mp.nstr(expected,22),relative=err))
        report['trace']=rows

    def test_lambda(self):
        rows=[]
        with mp.workdps(68):
            for point in [('.3','.5','.6'),('.17','.031','.4'),('.81','.95','.96')]:
                t,z,r=map(mp.mpf,point)
                A=1-t
                U=z*t*A/(1-z*t);K=t+A*r/(1-z*t)
                H=K**2-4*U*r
                C,B,D=rational(A,U,r,K,H)
                g0=6*r*(1-r)*(A/U+U/A+2*(t-U)/(A*U))
                self.assertLess(abs(mp.mpf(3)/4*(C[0]/U+D[0])-g0),mp.mpf('1e-55'))
                v=mp.sqrt(H)
                a=(K+v)/2
                lc=mp.log(U/a);lr=mp.log(U*r/(a*a))
                ref=mp.mpf(3)/4*((C[1]+C[0]*(2*lc-lr))/U-B[0]*lr/v+D[1])
                def cut(lam):
                    if lam<mp.mpf('1e-33'):return mp.zero
                    return (scalar(t,z,r,lam)-g0)/lam
                obs=mp.quad(cut,[0,U/K,1])
                err=abs(ref-obs)/max(1,abs(ref))
                self.assertLess(err,mp.mpf('1e-29'))
                rows.append(dict(t_z_r=point,finite_before_log_Ar=mp.nstr(ref,42),direct=mp.nstr(obs,42),error_scale=mp.nstr(err,7)))
        report['lambda']=rows

    def test_values(self):
        with mp.workdps(60):
            checks=quadrature()
            rows=[]
            for i,z in enumerate((ROOT/'data/nine_z.txt').read_text().split()):
                hi=longps.components(z,digits=55)
                alt=hpl(z)
                with mp.workdps(24):low=longps.components(z,digits=24)
                obs=[checks[j][i] for j in checks]
                diffs=[[abs(a/b-1) for a,b in zip(x,hi)] for x in [low,alt]+obs]
                self.assertLess(max(diffs[0]),mp.mpf('1e-34'))
                self.assertLess(max(diffs[1]),mp.mpf('1e-32'))
                self.assertLess(max(diffs[-1]),mp.mpf('3e-8'))
                table=lambda a:[mp.nstr(q,38) for q in a]
                rows.append(dict(z=z,closed=table(hi),hpl=table(alt),quadrature=list(map(table,obs)),
                                 relative=[[mp.nstr(q,8) for q in row] for row in diffs]))
            report['values']=dict(columns=['A_Pg','L_PS'],quadrature_orders=list(checks),
               relative_rows=['repeat_24','hpl_34']+list(checks),points=rows)

    def test_limits(self):
        with mp.workdps(72):
            d=mp.mpf('1e-23');L=mp.log(d)
            a,b=longps.components(d)
            self.assertLess(abs(a-mp.mpf(3)/4/d-mp.mpf(9)/10),mp.mpf('1e-20'))
            self.assertLess(abs(b-(3*L/4-mp.mpf(47)/16)/d-(11*L/10-mp.mpf(30847)/1800+4*mp.pi**2/3)),mp.mpf('1e-19'))
            a,b=longps.components(1-d)
            self.assertLess(abs(a-4/(3*d)-3*L-mp.mpf(49)/6),mp.mpf('1e-19'))
            self.assertLess(abs(b-(4*L/3-mp.mpf(22)/9)/d-(3*L**2/2+15*L/2-mp.mpf(169)/12+3*mp.pi**2/2)),mp.mpf('1e-18'))
        for x in (0,1,-1):
            with self.assertRaises(ValueError):longps.components(x)

    def test_moments(self):
        checks=[]
        with mp.workdps(50):
            grids=[moments_numeric(m,p) for m,p in [(28,6),(50,8)]]
            for i,key in enumerate(['A_Pg','L_PS']):
                for j in range(4):
                    target=moment(key,j)
                    if i==0 and j==0:self.assertEqual(target,-sy.Rational(205,6)+4*sy.pi**2)
                    exact=mp.mpf(str(target.evalf(47)))
                    vals=[a[i][j] for a in grids]
                    err=[abs(v-exact) for v in vals]
                    self.assertLess(err[-1],mp.mpf('1e-20'))
                    checks.append(dict(name=key,k=j,numeric=[mp.nstr(v,33) for v in vals],absolute_error=[mp.nstr(v,7) for v in err]))
        report['moments']=dict(grids=[[28,6],[50,8]],checks=checks)

    @classmethod
    def tearDownClass(cls):
        (ROOT/'results/longps_check.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':unittest.main()
