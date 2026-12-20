"""EERAD3 layer and Casimir projection. Coefficients of (alpha_s/2pi)^3
normalized to the Born width. All moments use 2 z^(k+1)(1-z).
"""
import argparse,csv
from pathlib import Path
import numpy as np
from reference_reduce import ROOT,OUT,RAW,read_hist
DATA=ROOT/'data'/'nsref'
LD=np.longdouble
LABELS=['CF3','CF2CA','CFCA2','CF2Tnf','CFCATnf','CFTnf2']

def colors(N=LD(3),nf=LD(5)):
    N,nf=LD(N),LD(nf)
    return (N-1/N)*np.array([N*N,1,1/N**2,N*nf,nf/N,nf**2],dtype=LD)

def casimirs(N=LD(3),nf=LD(5)):
    N,nf=LD(N),LD(nf)
    CF,CA,Tf=(N-1/N)/2,N,nf/2
    return CF*np.array([CF**2,CF*CA,CA**2,CF*Tf,CA*Tf,Tf**2],dtype=LD)

def transform(N=LD(3),nf=LD(5)):
    # input: L1..6, with physical colour already included
    # output: stripped Casimirs in LABELS order.
    rel=np.array([[0,0,8,0,0,0],
                  [0,-4,-8,0,0,0],
                  [2,2,2,0,0,0],
                  [0,0,0,0,-8,0],
                  [0,0,0,4,4,0],
                  [0,0,0,0,0,8]],dtype=LD)
    return rel/colors(N,nf)

def read_vv_moments(n):
    with (OUT/'reference_vv_moments.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['precision']=='orig' and
              int(r['n'])==n and LD(r['y0'])==LD('1e-6')]
    assert [int(r['k']) for r in rows]==list(range(5))
    return np.array([[LD(r[ch]) for ch in 'ABCDEF'] for r in rows])*colors()

def additivity(directory=DATA):
    """Common random numbers test, never included in the estimator."""
    out=[]
    for ch in ('VV','RV','RR'):
        for mode in ('eec','moms'):
            a=np.array([np.loadtxt(p,dtype=LD)[:,2] for p in
                sorted((directory/'additivity'/'results').glob(f'*{ch}.*.{mode}.dat'))])
            assert a.shape==(6 if ch=='RR' else 7,50 if mode=='eec' else 5)
            gap=a[0]-a[1:].sum(axis=0)
            norm=abs(gap)/(1+abs(a[0]))
            assert np.max(norm)<1e-9
            out.append(dict(channel=ch,mode=mode,n=len(gap),max_absolute=np.max(abs(gap)),
                            max_scaled=norm.max(),worst_index=int(np.argmax(norm))))
    return out

def read_vv(mode,n,cut=6):
    if mode=='eec':
        assert cut==6
        with (OUT/'nsref_vv.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if int(r['nr'])==(10 if n==20 else 6)]
        assert len(rows)==50
    else:
        with (OUT/'nsref_vv_beta.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if int(r['n'])==n and r['mode']==mode
                 and LD(r['y0'])==LD(f'1e-{cut}')]
        assert len(rows)==(9 if mode=='beta' else 5)
    return np.array([[LD(r[ch]) for ch in 'ABCDEF'] for r in rows])

def beta_seed(ch,cut):
    return (3300 if ch=='RR' else 3400)+10*cut+5

def extra_sweeps(directory,cut,ch,layer=5):
    """Return raw sweep integrals. Check them against the output file."""
    assert layer==5 or (layer==1 and ch=='RV' and cut==6)
    folder=directory/(f'beta{cut}' if layer==5 else 'lc')
    n=15 if layer==5 else 20
    lines=[r.split() for r in (folder/f'{ch}{layer}.log').read_text().splitlines()
           if r.startswith('NSREF')]
    assert len(lines)==3*n
    block={}
    for i,mode in enumerate(('eec','moms','beta'),1):
        mat=np.array([r[2:] for r in lines if int(r[1])==i],dtype=LD)
        seed=beta_seed(ch,cut) if layer==5 else 3501
        target=np.loadtxt(folder/'results'/f'Zqq.3j.{seed}.{ch}.{layer}.{mode}.dat',dtype=LD)
        assert mat.shape==(n,len(target))
        np.testing.assert_allclose(mat.mean(axis=0),target[:,2],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(mat.std(axis=0,ddof=1)/np.sqrt(n),target[:,3],rtol=1e-9,atol=1e-10)
        block[mode]=mat
    np.testing.assert_allclose(block['eec'].sum(axis=1),block['moms'][:,0],rtol=5e-7,atol=2e-7)
    np.testing.assert_allclose(block['beta'].mean(axis=1)/3,block['moms'][:,0],rtol=5e-7,atol=2e-7)
    return block

def raw_channel(ch,mode,directory=DATA,combine=True,refdata=RAW):
    """Columns L1..L6, raw integrated Monte Carlo mean and standard error."""
    seed=3100 if ch=='RR' else 3200
    vals=[read_hist(directory/'run'/'results',seed+i,ch,mode) for i in range(1,6)]
    vals.append(np.zeros_like(vals[0]) if ch=='RR' else
                read_hist(refdata/'cut'/'results',1506,'RV',mode))
    a=np.array(vals,dtype=LD).transpose(1,0,2)
    if combine:
        # Two independently adapted equal-size runs, no variance weighting.
        extra=extra_sweeps(directory,6,ch)[mode]
        a[:,4,0]=(a[:,4,0]+extra.mean(axis=0))/2
        a[:,4,1]=np.hypot(a[:,4,1],extra.std(axis=0,ddof=1)/np.sqrt(15))/2
        if ch=='RV':
            larger=extra_sweeps(directory,6,ch,layer=1)[mode]
            # Twice as many production samples in the second leading-colour run.
            a[:,0,0]=(a[:,0,0]+2*larger.mean(axis=0))/3
            a[:,0,1]=np.hypot(a[:,0,1],2*larger.std(axis=0,ddof=1)/np.sqrt(len(larger)))/3
    return a[:,:,0],a[:,:,1]

def project(mode,directory=DATA,combine=True,refdata=RAW):
    """Layer channels, stripped colour estimates and per-observable covariance."""
    scale=50 if mode=='eec' else 1
    best=scale*read_vv(mode,20)
    alt=scale*read_vv(mode,14)
    rv,rverr=raw_channel('RV',mode,directory,combine,refdata)
    rr,rrerr=raw_channel('RR',mode,directory,combine,refdata)
    rv,rverr,rr,rrerr=[a*scale for a in (rv,rverr,rr,rrerr)]
    layers=best+rv+rr
    errors=np.hypot(rverr,rrerr)
    names=LABELS+['NS']
    T=np.vstack([transform(),np.ones(6)])
    assert np.allclose(casimirs()@transform(),1)
    # Propagate only statistical Monte Carlo uncertainty, keeping colours correlated.
    out=layers@T.T
    quad=(best-alt)@T.T
    cov=np.array([(T*e**2)@T.T for e in errors])
    rows=[]
    columns=[]
    covariance=[]
    for idx in range(len(layers)):
        row=dict(z_lo=idx/50,z_hi=(idx+1)/50,z_mid=(idx+.5)/50) if mode=='eec' else dict(k=idx)
        for i,name in enumerate(names):
            row[name]=out[idx,i]
            row[name+'_err']=np.sqrt(cov[idx,i,i])
            row[name+'_VV_change']=abs(quad[idx,i])
            for j in range(i,len(names)):
                if cov[idx,i,j]!=0:
                    covariance.append(dict(mode=mode,index=idx,first=name,second=names[j],cov=cov[idx,i,j]))
        rows.append(row)
        for i in range(6):
            columns.append(dict(mode=mode,index=idx,layer=i+1,VV=best[idx,i],
                      VV_change=abs(best[idx,i]-alt[idx,i]),RV=rv[idx,i],RV_err=rverr[idx,i],
                      RR=rr[idx,i],RR_err=rrerr[idx,i],total=layers[idx,i],err=errors[idx,i]))
    return rows,columns,covariance

def compare_first(cols):
    """C-parameter, colour weights included. The quoted errors differ by source."""
    old=[[8816,37],[285.4,.4],[3.31,.03],[-6930,80],[-85.48,.07],[1123.5,.5]]
    independent=[[9800,100],[290,20],[7,5],[-6870,80],[-110,20],[1120,20]]
    rows=[]
    for x in cols:
        if x['mode']!='moms' or x['index']!=0:continue
        i=x['layer']-1
        rows.append(dict(layer=i+1,Cpar=3*x['total'],MC_err=3*x['err'],VV_change=3*x['VV_change'],
                         GDGH_0903_4658=old[i][0],GDGH_stat=old[i][1],
                         Weinzierl_0909_5056=independent[i][0],Weinzierl_total=independent[i][1]))
    assert len(rows)==6
    return rows

def check_cut(directory=DATA):
    """Matched y0 comparisons for CF^2 Tf nf. Use only the extra replica
    in each column so the two estimates have the same sampling effort."""
    factor=transform()[3,4]
    estimates={}
    rows=[]
    covrows=[]
    for cut in (6,7):
        raw={ch:extra_sweeps(directory,cut,ch) for ch in ('RV','RR')}
        mats={ch:np.hstack([raw[ch]['moms'],raw[ch]['beta']])*factor for ch in raw}
        cov=sum(np.cov(x.T,ddof=1)/len(x) for x in mats.values())
        codes=['I'+str(k) for k in range(5)]+['beta'+str(k) for k in range(9)]
        for i,name in enumerate(codes):
            for j in range(i,len(codes)):
                covrows.append(dict(y0=10.**(-cut),first=name,second=codes[j],cov=cov[i,j]))
        for mode in ('moms','beta'):
            vv=factor*read_vv(mode,20,cut)[:,4]
            change=abs(vv-factor*read_vv(mode,14,cut)[:,4])
            rv=factor*raw['RV'][mode]
            rr=factor*raw['RR'][mode]
            total=vv+rv.mean(axis=0)+rr.mean(axis=0)
            err=np.hypot(rv.std(axis=0,ddof=1),rr.std(axis=0,ddof=1))/np.sqrt(len(rv))
            for k in range(len(total)):
                vals=dict(VV=vv[k],VV_change=change[k],RV=rv[:,k].mean(),
                          RV_err=rv[:,k].std(ddof=1)/np.sqrt(len(rv)),RR=rr[:,k].mean(),
                          RR_err=rr[:,k].std(ddof=1)/np.sqrt(len(rr)),total=total[k],err=err[k])
                estimates[cut,mode,k]=vals
    for mode in ('moms','beta'):
        for k in range(5 if mode=='moms' else 9):
            x,y=(estimates[cut,mode,k] for cut in (6,7))
            row=dict(mode=mode,k=k)
            for prefix,tmp in [('cut6_',x),('cut7_',y)]:
                row.update({prefix+key:val for key,val in tmp.items()})
            row['diff7minus6']=y['total']-x['total']
            row['diff_err']=np.hypot(x['err'],y['err'])
            rows.append(row)
    return rows,covrows

def diagnostics(bins):
    vv=50*read_vv('eec',20)[:,5]
    vref=50*read_hist(RAW/'cut'/'results',1606,'VV','eec')
    solved=np.genfromtxt(OUT/'nf2_bin_comparison.csv',delimiter=',',names=True)
    pilot=np.genfromtxt(OUT/'reference_ns_pilot_bins.csv',delimiter=',',names=True)
    rows=[]
    for i,x in enumerate(bins):
        val=solved['weighted_mean'][i]
        assert abs(solved['z_lo'][i]-x['z_lo'])<1e-12
        gap=x['CFTnf2']-val
        diff=x['NS']-pilot['Cns_avg'][i]
        err=np.hypot(x['NS_err'],pilot['Cns_err'][i])
        rows.append(dict(z_lo=x['z_lo'],z_hi=x['z_hi'],L6_VV=vv[i],
                     L6_VV_MC=vref[i,0],L6_VV_MC_err=vref[i,1],
                     L6_VV_abs_diff=abs(vv[i]-vref[i,0]),L6_VV_pull=(vv[i]-vref[i,0])/vref[i,1],
                     CFTnf2_cut=x['CFTnf2'],CFTnf2_err=x['CFTnf2_err'],
                     CFTnf2_uncut=val,CFTnf2_abs_diff=abs(gap),CFTnf2_cut_minus_uncut=gap,
                     NS=x['NS'],NS_err=x['NS_err'],pilot=pilot['Cns_avg'][i],
                     pilot_err=pilot['Cns_err'][i],NS_abs_diff=abs(diff),NS_diff_err=err))
    return rows

def replicas(directory):
    rows=[]
    for layer,ch in ((1,'RV'),(5,'RV'),(5,'RR')):
        seed=(3100 if ch=='RR' else 3200)+layer
        a=read_hist(directory/'run'/'results',seed,ch,'moms')
        b=extra_sweeps(directory,6,ch,layer)['moms']
        x,y=b.mean(axis=0),b.std(axis=0,ddof=1)/np.sqrt(len(b))
        for k in range(5):
            rows.append(dict(layer=layer,channel=ch,k=k,base=a[k,0],base_err=a[k,1],
                        replica=x[k],replica_err=y[k],abs_diff=abs(x[k]-a[k,0]),
                        diff_err=np.hypot(y[k],a[k,1]),relative_weight=2 if layer==1 else 1))
    return rows

def vegas(directory=DATA):
    """Alternative EERAD3 log estimator, never used in the bin integration."""
    def get(ch,layer):
        if layer==6 and ch=='RR':
            return np.zeros(2)
        def read(path):
            s=next(line for line in path.read_text().splitlines() if 'Final total result' in line)
            a,b=s.split('result')[-1].split('+-')
            return np.array([float(a),float(b)])
        folder=RAW/'cut' if layer==6 else directory/'run'
        path=f'{ch}{layer}.log'
        full=read(folder/path)
        if layer==5 or (ch=='RV' and layer==1):
            k=2 if layer==1 else 1
            other=k*read(directory/('lc' if layer==1 else 'beta6')/path)
            full=np.array([full[0]+other[0],np.hypot(full[1],other[1])])/(1+k)
        return full
    vv=read_vv_moments(20)[0]
    rv=np.array([get('RV',i) for i in range(1,7)])
    rr=np.array([get('RR',i) for i in range(1,7)])
    spread=np.hypot(rv[:,1],rr[:,1])
    out=[]
    for name,row in zip(['L'+str(i) for i in range(1,7)]+LABELS+['NS'],
                  np.vstack([np.eye(6),transform(),np.ones(6)])):
        out.append(dict(name=name,I0=row@(vv+rv[:,0]+rr[:,0]),
              vegas_err=np.linalg.norm(row*spread),VV=row@vv,RV=row@rv[:,0],RR=row@rr[:,0]))
    return out

def write(name,rows):
    path=OUT/f'nsref_{name}.csv'
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(path.name,len(rows))

def build(directory=DATA):
    tables={}
    tables['additivity']=additivity(directory)
    bins,lb,cb=project('eec',directory)
    moms,lm,cm=project('moms',directory)
    for name in LABELS+['NS']:
        np.testing.assert_allclose(np.mean([x[name] for x in bins]),moms[0][name],
                                   atol=1e-5,rtol=1e-6)
    tables.update(bins=bins,moments=moms,layers=lb+lm,cov=cb+cm,Cpar=compare_first(lm))
    tables['CF2Tnf_cut'],tables['CF2Tnf_cov']=check_cut(directory)
    tables['diagnostics']=diagnostics(bins)
    tables['replicas']=replicas(directory)
    tables["vegas"]=vegas(directory)
    return tables

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',nargs='?',type=Path,default=DATA)
    tables=build(p.parse_args().directory)
    for name,rows in tables.items():
        write(name,rows)
    print('I0',tables['moments'][0])
