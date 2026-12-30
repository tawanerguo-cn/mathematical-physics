"""Assembly of equal angular test functions. The open-interval coefficient remains unavailable."""
from pathlib import Path
import csv,math,json,numpy as np
from v6nf2 import kernel,zs,base
R=base/'results'
def get(stem):
    with open(R/(stem+'.csv')) as f:return list(csv.DictReader(f))
def put(stem,rows):
    with open(R/(stem+'.csv'),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def keys(x):return x if x=='I0' else float(x)
def ix(file,col):return {keys(r[col]):r for r in get(file)}
def ref():
    # two within-bin models, each preserving the published bin area
    src=get('reference_1708_digitized')
    ds=np.array([[float(r[k]) for k in ['z_lo','z_hi','C_Fig1','C_Fig1_using_known_lower_orders']] for r in src])
    r,w=np.polynomial.legendre.leggauss(16)
    val=np.zeros((3,9));mass=np.zeros(9)
    for lo,hi,a,b in ds:
        if not math.isfinite(b):continue
        d=(hi-lo)/2
        t0,t1=np.log([lo/(1-lo),hi/(1-hi)])
        for z,p in zip(lo+(r+1)*d,d*w):
            t=np.log(z/(1-z))
            q=p*kernel(t)
            mass+=abs(q*zs*(1-zs)/(z*(1-z)))
            val+=np.array([b,b*2*d/((t1-t0)*z*(1-z)),a if math.isfinite(a) else b])[:,None]*q
    # A second readout comes from the weighted density. Use only to diagnose wide discrepancies.
    from scipy.special import ndtr,logit
    def cdf(z):
        q=logit(z)-logit(zs)
        if not 0<z<1:return np.full(9,float(z))
        return ndtr(q)+q*(7-q*q)*np.exp(-q*q/2)/(8*np.sqrt(2*np.pi))
    g=np.zeros(9);ext=np.zeros(9)
    for row in get('reference_1603_digitized'):
        lo,hi,y=(float(row[k]) for k in ['z_lo','z_hi','Fig6_weighted_C'])
        m=(cdf(hi)-cdf(lo))/(2*zs*(1-zs))
        if math.isfinite(y):g+=m*y
        else:ext+=m*float(row['Fig4_diff_rescaled'])
    return dict(zip(zs,np.vstack([val,g+ext,ext]).T))
def inputs():
    C=ix('v6c','z');X=ix('v6ff','obs');Y=ix('v6nf2','z');S=ix('v6sing','obs')
    D={z:(float(r['D_probe']),float(r['D_stat']),float(r['D3_probe'])+float(r['D4_probe']),float(r['D4_stat'])) for z,r in ix('EEC_NNLO_v5','z').items()}
    m=get('v5moments')[0]
    D['I0']=float(m['I_D']),float(m['I_D_stat']),float(m['D3'])+float(m['D4']),0.
    DD={(float(r['cut']),float(r['z']) if r['z'] else 'I0'):(float(r['D']),float(r['SE'])) for r in get('v5d5_narrow') if (r['h'] and float(r['h'])==1) or r['k']=='0'}
    AB={(float(r['cut']),keys(r['obs'])):r for r in get('v6ab')+get('v6ab_shell')}
    return AB,C,D,X,Y,S,DD
def weights(N,nf,charges):
    if N<2 or nf!=len(charges) or not any(charges):raise ValueError('Nc>=2, nf charges, nonzero current required')
    s=N-1/N
    return np.array([s*N*N,s,s/(N*N),s*N*nf,-s*nf/(8*N),s*nf*nf/8,
           sum(charges)**2/sum(e**2 for e in charges)*(N*N-1)*(N*N-4)/(N*N)])
def colors(x):
    A,B,C,D,E,F,S=x
    return np.array([8*C,-4*B-8*C,2*(A+B+C),E,4*D-E/2,F,S])
def contract(x,N,nf,charges):
    cf=(N-1/N)/2;f=nf/2
    return colors(x)@np.array([cf**3,cf**2*N,cf*N**2,cf**2*f,cf*N*f,cf*f*f,weights(N,nf,charges)[-1]])
def evaluate(*,obs,N=3,nf=5,charges=(2,-1,-1,2,-1),cut=1e-6,dc=1e-8,tables=None):
    """obs='I0' or one of the nine h=1 logit centers, never a point value."""
    AB,C,D,X,Y,S,DD=tables or inputs()
    a=AB[cut,obs]
    d,de,d34,d4e=D[obs]
    if dc!=1e-8:
        a5,a5e=DD[dc,obs];d=d34+a5;de=math.hypot(d4e,a5e)
    x=np.asarray([a['A'],a['B'],C[obs]['C_ant'],d,X[obs]['FFf'],Y[obs]['Fff'],S[obs]['S']],float)
    e=np.asarray([a['A_se'],a['B_se'],C[obs]['SE'],de,X[obs]['FFf_se'],0,S[obs]['S_se']],float)
    w=weights(N,nf,charges)
    v=float(w@x)
    assert np.isfinite(e).all() and math.isclose(v,contract(x,N,nf,charges),abs_tol=1e-8,rel_tol=1e-11)
    cov=float(a["cov_AB"])
    assert abs(cov)<=e[0]*e[1]+1e-8
    # Individual SE are retained. No assumed A/B independence for the linear sum.
    out=dict(obs=obs,h='' if obs=='I0' else 1,C_point='INCOMPLETE',AB_cut=cut,D5_cut=dc,
            AB_flags=a['A_flag']+'|'+a['B_flag'],probe=v,SE_cov=math.sqrt((w*e)@(w*e)+2*w[0]*w[1]*cov),cov_AB=cov,SE_linear=np.sum(abs(w)*e),
            NS_probe=w[:-1]@x[:-1])
    for k,b,s,t in zip(('A','B','C_ant','D','FFf','Fff','S'),x,e,w):
        out[k]=b;out[k+'_se']=s;out['weighted_'+k]=b*t
    for k,b in zip(('FFF','FFA','FAA','FAf'),colors(x)[[0,1,2,4]]):out[k]=b
    return out
def main():
    data=inputs();fig=ref();out=[];scan=[]
    for z in [*zs,'I0']:
        r=evaluate(obs=z,tables=data)
        for c in (1e-4,1e-5,1e-6,1e-7):
            q=evaluate(obs=z,tables=data,cut=c,dc=c)
            scan.append(q)
            r['common_'+str(c)]=q['probe']
        r['AB_prev_minus_now']=evaluate(obs=z,tables=data,cut=1e-5)['probe']-r['probe']
        sh=data[0][1e-7,z]
        r['AB_next_minus_now']=evaluate(obs=z,tables=data,cut=1e-7)['probe']-r['probe']
        r['AB_next_minus_now_SE']=math.sqrt((24*float(sh['delta_A_se']))**2+(8/3*float(sh['delta_B_se']))**2+128*float(sh['delta_cov_AB']))
        b=fig.get(z,['']*5);r.update(fig1603_weighted=b[3],fig1603_missing_first_bin_est=b[4],fig_bin_constant=b[0],fig_logit_constant=b[1],fig_alt=b[2],
        fig_delta=r['probe']-b[0] if z!='I0' else '',fig_abs_delta=abs(r['probe']-b[0]) if z!='I0' else '')
        out.append(r)
        print(z,*[round(r[t],4) for t in ('probe','SE_cov','SE_linear','AB_prev_minus_now')],r['fig_bin_constant'],r['AB_flags'])
    put('EEC_NNLO_v6',out);put('v6cuts',scan)
    cp=[]
    for a,(k,v,err) in enumerate(zip(('A','B','C_ant','D','FFf','Fff'),(8816,285.4,3.31,-6930,-85.48,1123.5),(37,.4,.03,80,.07,.5))):
        p=3*r['weighted_'+k]
        cp.append(dict(input=k,moment_contribution=p,stat=3*abs(weights(3,5,(2,-1,-1,2,-1))[a])*r[k+'_se'],ref_0903=v,ref_stat=err,delta=p-v))
    put('v6cpar',cp)
if __name__=='__main__':main()
