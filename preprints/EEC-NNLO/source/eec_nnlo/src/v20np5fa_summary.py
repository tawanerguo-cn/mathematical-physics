"""Combine independent diagonal replicas with FFF and FFA. Retain shared exchange."""
import json,sys,math,numpy as np
from v20np5fa_bulk import angular,load,root
from v20np5fa_kernels import save
from v20pure import read
Z=(.25,.5,.75)
def scale(d):
    return np.array([d**k/math.factorial(k)for k in range(4,-1,-1)])
def stats(x):
    x=np.asarray(x)
    return [float(x.mean()),float(x.std(ddof=1)/np.sqrt(len(x)))]
def inputs(z):
    key=str(z)
    f=read('v20pure_three')['points'][key]
    a=read('v20mix_three')['points'][key]
    identkey={'0.25':'v20ident_quarter','0.5':'v20ident_half','0.75':'v20ident_threequarter'}[key]
    E=read(identkey)
    W=np.array(E['local_replicates'])[:,-1,:]+np.array(E['transfer3'])+np.array(E['transfer4'])
    assert np.max(abs(W@[1,2,4]))<2e-8
    assert np.max(abs(W.mean(0)-np.array(E['total_means'][-1])))<2e-8
    H3=float(read('v20hard')['points'][key]['total'][2])
    if z==.5:
        H4src='v20virt_psummary';h=read(H4src)
        H4=h['H4'][2]
        diff=h['grid']['difference'][-1][2]
        movements=h['grid']['sum_cell_changes'][-1][2]
    else:
        H4src='v20mixH4_'+key+'_10_5';h=read(H4src);l=read('v20mixH4_'+key+'_8_4')
        H4=h['H4'][2]
        diff=H4-l['H4'][2]
        movements=np.sum(abs(np.array(h['cells'])-np.array(l['cells'])),0)[2]
    F=float(f['H5_3g']+W[:,0].mean());A=float(a['H5_3g']+W[:,1].mean())
    base=(F+2*A)/4
    indep=(f['stability']['gg_scramble_se']/4)**2+(a['scramble_se']['no_exchange'][4]/2)**2
    ident=np.cov(W.T)/len(W)
    other=float(np.sqrt(indep+ident[2,2]))
    old=next(p['result']for p in load_external('v20np5b_table')['points']if p['color']=='FAA'and p['z']==z)
    return dict(H3=H3,H4=H4,H4_source=H4src,H4_last_change=diff,H4_absolute_cell_changes=float(movements),
                subtracted=base,H5_FFF=F,H5_FFA=A,other_se=other,
                FFF_3g=f['H5_3g'],FFA_3g=a['H5_3g'],exchange_baseline=W.mean(0).tolist(),
                FF_exchange_source=identkey,exchange_covariance=ident.tolist(),
                FFF_3g_se=f['stability']['gg_scramble_se'],FFA_3g_se=a['scramble_se']['no_exchange'][4],
                H5_old=old['H5'],H5_old_se=old['scramble_se'])
def load_external(key):return read(key)
def diagonal(z,blocks,shift=18,ncounter=32,nface=30,prevface=None,prevcounter=None,m=3,az=1):
    rows=[];raw=[];seen=set()
    for tag,n,i,count in blocks:
        for j in range(i,i+count):
            assert j not in seen
            seen.add(j)
            name='bulk_%s_%s_%d_%d'%(tag,z,n,j)
            p=load(name)
            assert p['cap']==3 and all(m&8192 and m&7168==7168 for m in p['mode'])
            raw.append(p)
            rows.append(p['total'])
    assert len(set(p['n']for p in raw))==1
    prevface=prevface or (24 if z==.5 else 22)
    prevcounter=prevcounter or ncounter-6
    allang=angular(z,n=nface,ncounter=ncounter,m=m,az=az)
    prev=angular(z,n=prevface,ncounter=ncounter,m=m,az=az)
    cr=angular(z,n=nface,ncounter=prevcounter,m=m,az=az)
    out=np.array(rows)+allang
    S=scale(shift)
    est=out@S
    versions={str(k):stats(out@scale(k))for k in [0,6,12,18,24]}
    prefixes=[stats((allang+np.array([p['prefixes'][j]for p in raw]))@S)for j in range(3)]
    return dict(LC_H5=stats(est)[0],LC_se=stats(est)[1],
                LC_raw=versions['0'][0],LC_raw_se=versions['0'][1],
                scale=shift,scale_tests=versions,prefixes=prefixes,
                pole_check=out.mean(0).tolist(),pole_se=(out.std(0,ddof=1)/np.sqrt(len(out))).tolist(),
                replicas=out.tolist(),blocks=blocks,ncounter=ncounter,nface=nface,m=m,az=az,
                prevface=prevface,prevcounter=prevcounter,deterministic=allang.tolist(),
                pair_delta=(allang-prev).tolist(),pair_scale_delta=float((allang-prev)@S),
                counter_delta=(allang-cr).tolist(),counter_scale_delta=float((allang-cr)@S),
                time_seconds=sum(p['elapsed']for p in raw),
                extrema=[float(est.min()),float(est.max())])
def merge(z,d):
    I=inputs(z);H5=d['LC_H5']/4-I['subtracted']
    total=H5+I['H3']+I['H4']
    sem=float(np.hypot(d['LC_se']/4,I['other_se']))
    raw=d['LC_raw']/4-I['subtracted']
    return dict(z=z,H5=H5,total=total,sem=sem,H5_raw=raw,total_raw=raw+I['H3']+I['H4'],
                sem_raw=float(np.hypot(d['LC_raw_se']/4,I['other_se'])),**I,**d)
def make(rec,label='summary',ncounter=32):
    out={'scope':'Open z, Born dz (alpha_s/(2*pi))^3. H5_diag=H5_FFF+2H5_FFA+4H5_FAA.',
     'warning':'Errors are scramble scatter only. They omit grid drift, tails and theoretical systematics. The scale shift multiplies the whole Mellin series, including analytic terms. Raw sums at scale zero are retained. LC_H5 has no same-flavour exchange. The individual colours use the archived v20ident baseline. Any later v20cmex boundary correction belongs in the combined table exactly once.',
     'sources':['v20hard','v20pure_three','v20mix_three','v20virt_psummary','v20mixH4','v20np5fa_*']}
    for z,blocks in rec.items():
        row=merge(z,diagonal(z,blocks,ncounter=ncounter))
        print(z,[(k,round(row[k],4))for k in ('LC_H5','LC_se','H5','total','sem','total_raw','sem_raw')],flush=True)
        out[str(z)]=row
    save(label,out)
    return out
if __name__=='__main__':
    rec={z:[('main',16,80010+100*i,8)]for i,z in enumerate(Z)}
    make(rec)
