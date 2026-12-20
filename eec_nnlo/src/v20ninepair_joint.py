"""Correlated scramble diagnostics for the selected FFF+FFA+FAA contribution."""
from math import fsum
import statistics
import numpy as np
from v20threepoints import check,EM

def check_psd(v):
    if not np.allclose(v,v.T,rtol=1.e-12,atol=1.e-8):raise ArithmeticError('nonsymmetric covariance')
    if np.min(np.linalg.eigvalsh(v))<-1.e-8*max(1.,v.diagonal().max()):raise ArithmeticError('negative covariance mode')

def build(d,get):
    order=[float(z)for z in d['points']]
    if not d['complete']or d['preference']!='matched'or 'exchange_covariance'not in d:return
    if not all('FFA'in r['alternate_inputs'] for r in d['points'].values()):return
    if any(r['sources']['FFF'].startswith('v20ninepure_progress')for r in d['points'].values()):return
    N=len(order)
    w=np.array(list(map(float,EM[:3])))
    E=np.array(d['exchange_covariance']['covariance'])
    check_psd(E)
    X=np.zeros((N,N));Y=X.copy();R=X.copy()
    weights=np.tile(w,(N,1))
    active=[]
    for i,z in enumerate(order):
        r=d['points'][str(z)];a=r['diagnostics']
        X[i,i]=a['FFF']['GG_stderr']**2
        Y[i,i]=a['FFA']['scramble_se']['no_exchange'][-1]**2
        lc='LC_H5'in a['FAA']
        if lc:
            active.append(z)
            weights[i]=[w[0]-w[2]/4,w[1]-w[2]/2,w[2]/4]
            R[i,i]=a['FAA']['LC_se']**2
        else:R[i,i]=a['FAA']['scramble_se']**2
    def add(matrix,angles,block):
        ids=[order.index(float(z))for z in angles]
        for j,t in enumerate(ids):check(matrix[t,t],block[j][j])
        matrix[np.ix_(ids,ids)]=block
    for b in get('v20nine_FFF')['GG_covariance']:
        add(X,b['angles'],b['covariance_of_mean'])
    m=d['side_covariance_H5_3g_FFA']
    add(Y,m['order'],np.array(m['parts']['P'])+np.array(m['parts']['GG']))
    central=[.25,.5,.75]
    samples=[];seedset=[]
    for z in central:
        row=d['points'][str(z)]['alternate_inputs']['FFA']
        p=get(row['sources']['Q'])
        vals=[fsum(v[-1]for block in rep for v in block)for rep in p['replicas']]
        check(statistics.stdev(vals)/len(vals)**.5,row['scramble_se']['P'][-1])
        samples.append(vals);seedset.append((p['seed'],len(vals)))
    if len(set(seedset))!=1:raise ValueError('central P scrambles changed')
    for i,zi in enumerate(central):
        for j,zj in enumerate(central):
            if i!=j:Y[order.index(zi),order.index(zj)]=statistics.covariance(samples[i],samples[j])/len(samples[i])
    # External LC blocks may share scrambles across the two largest angles.
    outer=[z for z in active if z not in central]
    missing=None
    if len(outer)>1:
        doc=get('v20np5fa_outer')
        m=doc.get('covariance',doc.get('LC_covariance'))
        if isinstance(m,dict)and 'order'in m and 'matrix'in m:
            add(R,m['order'],m['matrix'])
        elif isinstance(m,dict)and 'angles'in m and 'LC'in m:
            add(R,m['angles'],m['LC'])
        else:missing='Outer LC cross-angle covariance pending.'
    check_psd(X);check_psd(Y);check_psd(R)
    a,b,c=weights.T
    q=E[0::3,0::3]+X
    s=E[1::3,1::3]+Y
    xy=E[0::3,1::3]
    V=(np.outer(a,a)*q+np.outer(b,b)*s+np.outer(c,c)*R+
       np.outer(a,b)*xy+np.outer(b,a)*xy.T)
    check_psd(V)
    for i,z in enumerate(order):
        row=d['points'][str(z)]
        sc=row.get('central_sampling',row.get('side_sampling'))
        if z in active:check(V[i,i],sc['weighted_three_se']**2)
        else:
            C=np.array(sc['matched_FFF_FFA_covariance'])
            check(V[i,i],float(w[:2]@C@w[:2]+w[2]**2*R[i,i]))
        row['weighted_three_scramble_se']=float(V[i,i]**.5)
    return dict(order=order,matrix=V.tolist(),LC_angles=active,weights=weights.tolist(),
       FFF_no_exchange=X.tolist(),FFA_no_exchange=Y.tolist(),LC_or_direct_FAA=R.tolist(),
       scope='Born and total share this SU(3) weighted FFF+FFA+FAA scramble component. Only shared numerical samples are correlated. This excludes all input and quadrature systematics, other colours and unobserved tails.',
       warning=missing)
