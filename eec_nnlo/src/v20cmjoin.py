"""No-cut C parameter: three independent sums and integration diagnostics.

Input H3,H4,H5 are matched in the scheme of v20virt unless stated otherwise.
The total FFf is a single branch. Its inferred H5 is only a bookkeeping check.
"""
from pathlib import Path
import hashlib,json
from fractions import Fraction
from math import sqrt
import numpy as np
from flint import arb,ctx
import sympy as sp

root=Path(__file__).resolve().parents[1]
res=root/'results'
cols='FFF FFA FAA FFf FAf Fff S'.split()
names=['hard_c','hard_moments','hardff_moments','cm4','cmpure','cmmix_summary',
       'cmlc_summary','cmex','cmab_total','cmna','cms_summary','closed']
N=3
nf=5
F=Fraction(N*N-1,2*N)
A=Fraction(N)
f=Fraction(nf,2)
weights=[F**3,F*F*A,F*A*A,F*F*f,F*A*f,F*f*f,Fraction(40,99)]
def read(x):
    p=res/('v20'+x+'.json')
    b=p.read_bytes()
    return json.loads(b),hashlib.sha256(b).hexdigest()
def n_basis():
    """Each row includes the numerical factor at the indicated N,nf."""
    z=Fraction(0)
    Q=[[z]*7 for _ in range(7)]
    Q[0][:3]=[F*N*N/4,F*N*N/2,F*N*N]
    Q[1][:2]=[-F/2,-F/2]
    Q[2][0]=F/(4*N*N)
    Q[3][3:5]=[F*f*N/2,F*f*N]
    Q[4][3]=-F*f/(2*N)
    Q[5][5]=F*f*f
    Q[6][6]=weights[6]
    assert [sum(x)for x in zip(*Q)]==weights
    return Q
def check_close(a,b,eps=5.e-10):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b)))<eps,(a,b)
def calc():
    D={};sha={}
    for x in names:D[x],sha[x]=read(x)
    a,b,d=D['hard_c'],D['cm4'],D['hardff_moments']
    h1,h2,h3=D['cmpure'],D['cmmix_summary'],D['cmlc_summary']
    e,ab,na,S=D['cmex'],D['cmab_total'],D['cmna'],D['cms_summary']
    w=np.asarray(weights,float)
    assert cols==b['columns']==a['columns']==D['hard_moments']['columns']
    assert cols[:3]==e['colors']
    s=S['primary']
    with ctx.workdps(60):
        A3=D['hard_moments']['moments']['C']['vector']
        for x,k in zip(A3,cols,strict=True):
            assert arb(x).overlaps(arb(a['decimal'][k],arb('1e-35')))
    t3=np.array([float(a['decimal'][c])for c in cols])
    t4=np.array([b['H4'][c]for c in cols])
    assert list(map(str,weights))==['64/27','16/3','12','40/9','10','25/3','40/99']
    check_close([t3[4],t4[4]],[na['H3'],na['H4']])
    check_close(t3[-1],s['H3'])
    check_close(t4[-1],s['H4_P'])
    check_close(t4[5],float(d['Fff']['C']['H4_decimal']))
    check_close(t4@w,b['SU3_nf5']['H4'])
    # Leading colour is independent of the identical-line exchange.
    u=np.array([1.,2.,4.])
    ex=np.asarray(e['total'])
    ecov=np.asarray(e['covariance'])
    check_close(u@ex,0)
    check_close(u@ecov,0)
    check_close(ecov,np.transpose(ecov))
    check_close(np.sqrt(np.diag(ecov)),e['stderr'])
    lead=h3['estimate']['H5']
    g=np.array([h1['H5_3g'],h2['H5_3g'],lead])
    B=np.array([[1,0,0],[0,1,0],[-.25,-.5,.25]])
    tr=B@g
    t5=np.r_[tr+ex,ab['value']-t3[3]-t4[3],na['H5'],0,s['H5_P_from_shift']]
    check_close(u@t5[:3],lead)
    check_close(t4[-1]+t5[-1],s['H4_Q']+s['H5_Q'])
    C=t3+t4+t5
    check_close(C[3:],[ab['value'],na['total'],float(d['Fff']['C']['total_decimal']),s['S']])
    check_close(C[5],float(sp.N(sp.sympify(d['Fff']['C']['total']),50)))
    y=np.array(n_basis(),float)@C
    check_close(y.sum(),w@C)
    # Use the exchange covariance in the physical basis. The 3g estimates
    # use independent scramble streams in the FFF, FFA, LC basis.
    noise=np.array([h1['scramble_se'],h2['stderr'],h3['estimate']['se']])
    cov=B@np.diag(noise**2)@B.T+ecov
    assert np.linalg.eigvalsh(cov).min()>0
    Q=np.array(n_basis(),float)[:3,:3]
    check_close(Q@cov@Q.T,(Q@B)@np.diag(noise**2)@(Q@B).T+Q@ecov@Q.T)
    def contribution(v):
        r=v@B
        V1=(r*noise)**2;V2=v@ecov@v
        check_close(v@cov@v,V1.sum()+V2)
        return dict(reweighted_3g=r.tolist(),variance_3g=V1.tolist(),variance_ex=V2,
                    overall_se=sqrt(float(V1.sum()+V2)))
    t5err=contribution(w[:3])
    # Deterministic and statistical changes are different quantities.
    # The abelian branch uses the recombined total, NOT H4 and a fixed H5.
    strides=np.array([b['diagnostic'][k] for k in cols])
    strides[3:]=[0,na['H4_diagnostic'],0,0]
    change={}
    for run in dict.fromkeys([b['primary'],b['previous'],b['cross']]):
        x=np.array(b['runs'][run]['H4'])
        x=np.r_[x[:3],t4[3],x[4],t4[5:]]
        delta=x-t4
        change[run]=dict(change_H4=delta.tolist(),delta_weighted=w@delta,
                         C_fixed_rest=w@(C+delta),N2_delta=3*(u@delta[:3]))
    check_close(change[b['primary']]['delta_weighted'],0)
    assert b['primary'] in na['H4_runs']
    nd=h3['deterministic']
    nearest=min((v for x,v in nd.items()if x!=h3['central_grid']),key=lambda q:q['L1projection18'])
    delta5=[h1['diagnostics']['lower_last_change'],abs(h2['grids']['last_change'][-1]),nearest['L1projection18']]
    grid5=sum(abs(x)*abs(y)for x,y in zip(w[:3]@B,delta5))+np.abs(w[:3])@np.abs(e['E4_last_change'])
    diag=dict(H4_runs_kept_else_fixed=change,H4_diagnostic_used=dict(zip(cols,strides)),
         H4_weighted_triangle=w@strides,H5_3g_grid_L1=delta5,
         H5_weighted_3g_and_ex_grid=grid5,FFf_grid=ab['stability']['including_exchange_step'],
         FAf_H5_grid=na['H5_diagnostic'],singlet_grid=abs(S['diagnostic']['change_S_vs_previous']),
         H5_leading_lower_scale={k:v[0]-lead for k,v in h3['estimate']['scales'].items()},
         note='Separate sensitivity summaries. No joint confidence claim. The AB branch is fixed in every H4 variation.')
    # Physical contact and plus terms. Both endpoints vanish against this test function.
    # integral 0..1 of (1-z) log(z)^j is (-1)^j j! (1-1/2^(j+1)).
    def singular(c):
        h=D['closed']['colors'][c]['distribution']
        return sp.expand(6*sum((-1)**i*sp.factorial(i)*(1-2**(-sp.Integer(i)-1))*sp.sympify(t)
                                for typ in ('small','back')for i,t in enumerate(h[typ])))
    sc=[singular(c)for c in cols]
    p=np.asarray([float(sp.N(x,40))for x in sc])
    # Exact moments of R of order 0,1 and the corresponding estimate of order 2.
    def mu(c,j):
        return float(sp.N(sp.sympify(D['closed']['colors'][c]['distribution']['mu'+str(j)]),40))
    u1=np.array([mu(c,1)for c in cols])
    u2=u1-(C-p)/6
    nf5sc=sp.expand(sum(x*y for x,y in zip(weights,sc)))
    def fmt(i):
        return dict(H3=t3[i],H4=t4[i],H5=t5[i],H5_inferred=i==3,total=C[i],
                    Born_weight=str(weights[i]),weighted=w[i]*C[i],singular_exact=str(sc[i]),
                    singular=p[i],regular=C[i]-p[i],R_z2=u2[i])
    nbasis='N^2 N^0 N^-2 N*nf nf/N nf^2 S'.split()
    def phys(q):
        return dict(H3=q@t3,H4=q@t4,H5=q@t5,total=q@C,
                    singular=q@p,regular=q@(C-p),R_z2=q@u2)
    ns=w.copy();ns[-1]=0
    out=dict(scope='No cut. 6 integral z(1-z) C(z) dz. Born, a=alpha_s(Q)/(2pi), order a^3.',
       assumptions='H4 uses the corrected primary grid, FFf is a complete independent branch, S is the P recoil split. Errors are not rigorous.',
       sha256=sha,colors={c:fmt(i)for i,c in enumerate(cols)},nf5=phys(w),nf5_non_singlet=phys(ns),
       nf5_singular_exact=str(nf5sc),N_expansion=dict(zip(nbasis,y.tolist())),
       N_matrix=[[str(t)for t in row]for row in n_basis()],
       H5_3g=dict(input_FFF_FFA_LC=g.tolist(),result=tr.tolist(),exchange=ex.tolist()),
       H5_sampling=dict(covariance_colors=cov.tolist(),covariance_N=(Q@cov@Q.T).tolist(),
            noise_FFF_FFA_LC=noise.tolist(),nf5=t5err),diagnostics=diag)
    return out
if __name__=='__main__':
    a=calc()
    s=json.dumps(a,indent=1,allow_nan=False)+'\n'
    (res/'v20cmjoin.json').write_text(s,encoding='utf8')
    print(a['nf5'],a['nf5_non_singlet']['total'])
    print(a['N_expansion'])
    print(a['H5_sampling']['nf5'],a['diagnostics'])
