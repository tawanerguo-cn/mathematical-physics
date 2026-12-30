"""Moment projections isolating regular-power corrections from endpoint data.
No extrapolation of the missing contact term. Born normalization, a=alpha_s/(2*pi).
"""
from audit3_gl import N,D,weight,nlo
import numpy as np
import math,mpmath as mp,csv,json,sys
from scipy.special import roots_legendre
import endpoints as e
from audit3_lp import prediction,L
from functools import lru_cache
import sympy as sy

def read(tag):
    return json.loads((D/('%s.json'%tag)).read_text())
def coeffs(n):
    def col(a):return float(a.expand().coeff(e.CF,n-1).coeff(e.F,1).evalf(30))
    c,d=[np.array(list(map(col,f(n)))) for f in (e.small,e.back)]
    return c,d,col(e.total(n)),col(e.v1(n))

def A_B(n,m):
    """D_k[(1-x)^n], D_k[x^n]. D_k=[ln^k(x)/x]_+."""
    p=np.zeros(m+1);p[0]=1
    for j in range(1,int(n)+1):
        for k in range(1,m+1):p[k]-=p[k-1]/j
    f=np.array([float(math.factorial(k)) for k in range(m)])
    return p[1:]*f,f*(-1.)**np.arange(m)/n**(1.+np.arange(m))
def lp(c,d,N=N):
    def moment(n):
        a,b=A_B(n,max(len(c),len(d)))
        return [c@a[:len(c)]+d@b[:len(d)],d@a[:len(d)]+c@b[:len(c)]]
    return np.array([moment(n) for n in N]).T
def nlo_input(m):
    # cubic endpoint smoothing; compute z to enough digits for quadrature nodes nearest 1.
    with mp.workdps(40):
        t,w=roots_legendre(m)
        r=np.zeros(2*len(N))
        for u,p in zip(t,w):
            a=(1+mp.mpf(str(u)))/2;b=1-a
            z=a**3*(10-15*a+6*a*a)
            y=b**3*(10-15*b+6*b*b)
            J=float(15*p*a*a*b*b*nlo.nf(str(z)))
            w0=weight(float(z))[0,:len(N)]
            w1=weight(float(y))[0,:len(N)]
            r+=np.r_[w0,w1]*J
    return r.reshape(2,len(N))
def beta_project():
    """W_N=-z(1-z)*sum_{j=0}^{N-2} z^j or (1-z)^j in the Bernstein basis."""
    n0=N[N<=10]
    mat=np.array([[sum(math.comb(k,j)/math.comb(8,j) for j in range(int(n)-1))/(-54) for k in range(9)] for n in n0])
    rep=np.array(read('primary_beta_cov')['replicates'])
    return np.stack([rep@mat[:,::-1].T,rep@mat.T],axis=1)
@lru_cache(None)
def endpoint_array(k):
    d=prediction()
    return [np.array([float(x) for x in reversed(sy.Poly(block[k],L).all_coeffs())]) for block in d.values()]
def gl_input(n):
    d=read('audit3_gl%d'%n)
    assert np.array_equal(d['N'],N)
    z=np.array(d['z'])
    t,w=roots_legendre(n)
    assert np.array_equal(z,(1+t)/2)
    W=weight(z)
    out=[]
    for k,vals in zip(d['columns'],np.array(d['d']).T):
        c,q=endpoint_array(k)
        lead=np.polyval(c[::-1],np.log(z))/z+np.polyval(q[::-1],np.log1p(-z))/(1-z)
        delta=((vals-lead)*(w/2))@W
        out.append(delta.reshape(2,-1)+lp(c,q)-lp(c,q,[1]))
    return np.array(out)
def mc_input(tag):
    d=read('audit3_mc_'+tag)
    assert np.array_equal(d['N'],N) and len(d['rows'])==d['reps']
    return np.array(d['rows']).transpose(1,0,2,3)
def mean(a):return a.mean(axis=0)
def se(a):return a.std(axis=0,ddof=1)/np.sqrt(len(a))
def assemble(g,mc,b):
    V,D3,F0,X=g
    Fmc,Rmc,Bmc,Hmc=mc
    raw=V+D3+X-10*F0/9+Rmc+Bmc+Hmc
    ctrl=raw+6*(Fmc-F0)
    return raw,ctrl,Fmc-F0,Bmc-b
def save(tag,rows):
    with (D/(tag+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def run(tag='main'):
    c,d,r,v1=coeffs(3)
    nloc,nlod,nlor,nlov1=coeffs(2)
    nlov0=float(e.v0(2).expand().coeff(e.CF).coeff(e.F))
    base=float(sy.sympify(read('moments_contacts')['FFf']['known_base']).evalf(30))
    b=nlo_input(240)
    change=b-nlo_input(152)
    print('nlo max change',abs(change).max())
    ncorr=nlor/2+b-lp(nloc,nlod)-np.array([nlov0,nlov1])[:,None]
    G=[gl_input(n) for n in (84,140,216)]
    MC=mc_input(tag)
    raw,ctrl,fres,bres=assemble(G[-1],MC,1.5*b)
    old=[assemble(x,MC,1.5*b)[1] for x in G[:-1]]
    delta=mean(ctrl-old[1])
    dr0=mean(old[1]-old[0])
    lres=lp(c,d)
    reg=r/2+ctrl-lres
    beta=beta_project()
    print('nlo contacts',nlov0,nlov1,'r/2, v1, base',r/2,v1,base)
    rows=[]
    for j,side in enumerate(['forward','back']):
        for k,n in enumerate(N):
            x=dict(side=side,N=int(n),W=mean(ctrl)[j,k],W_se=se(ctrl)[j,k],
                  W_raw=mean(raw)[j,k],W_raw_se=se(raw)[j,k],GL_216_140=delta[j,k],GL_140_84=dr0[j,k],
                  F0_dev=mean(fres)[j,k],F0_se=se(fres)[j,k],B1p5_dev=mean(bres)[j,k],B1p5_se=se(bres)[j,k],
                  LP=lres[j,k],V_eff=mean(reg)[j,k],NLO_reg=ncorr[j,k],NLO_dGL=change[j,k])
            if j==1:x['back_reg']=x['V_eff']-v1
            else:x['back_reg']=''
            if n<=10:x.update(beta=mean(beta)[j,k],beta_se=se(beta)[j,k],beta_pull=(x['W']-mean(beta)[j,k])/np.hypot(x['W_se'],se(beta)[j,k]))
            else:x.update(beta='',beta_se='',beta_pull='')
            rows.append(x)
            if n in (2,8,32,128,512,2048):
                print(side,n,*['%.5g'%x[key] for key in ('W','W_se','V_eff','GL_216_140','NLO_reg')],'F pull',x['F0_dev']/x['F0_se'],'B pull',x['B1p5_dev']/x['B1p5_se'])
    save('audit3_endpoint_'+tag,rows)
    ds=[]
    for j,side in enumerate(['forward','back']):
        for k,n in enumerate(N):
            if not np.any(N==2*n):continue
            l=list(N).index(2*n)
            dif=ctrl[:,j,l]-ctrl[:,j,k]
            lpd=lres[j,l]-lres[j,k]
            ds.append(dict(side=side,N=int(n),difference=mean(dif),difference_se=se(dif),LP_difference=lpd,
                           diff_minus_LP=mean(dif)-lpd,dGL=delta[j,l]-delta[j,k]))
    save('audit3_differences_'+tag,ds)
    out=dict(tag=tag,N=N.tolist(),order='forward all N then back all N',c=c.tolist(),d=d.tolist(),
             r=r,v1=v1,base=base,replicates=ctrl.tolist(),
             covariance=(np.cov(ctrl.reshape(len(ctrl),-1).T)/len(ctrl)).tolist())
    (D/('audit3_cov_'+tag+'.json')).write_text(json.dumps(out,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':run(*sys.argv[1:])
