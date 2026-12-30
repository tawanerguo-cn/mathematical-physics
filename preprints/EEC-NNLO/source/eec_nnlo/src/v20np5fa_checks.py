"""Paired convergence and independent endpoint checks, with no new point sets."""
from v20np5fa_kernels import save,load
from v20np5fa_summary import scale,stats
from v20pure import read
import numpy as np

def readblocks(row):
    z=row['z']
    for tag,n,first,count in row['blocks']:
        for i in range(first,first+count):
            b=load('bulk_%s_%s_%d_%d'%(tag,z,n,i))
            assert (b['z'],b['n'],b['seed'])==(z,n,i)
            yield b

def covmean(a):
    a=np.asarray(a)
    return np.atleast_2d(np.cov(a.T,ddof=1))/len(a)

def audit(row,exchange):
    z=row['z']
    grid=48 if z>.8 else 42
    ref=np.array(load('dlog_%s_%s'%(z,grid))['series'])
    full=np.array(row['replicas'])
    bulk=list(readblocks(row))
    n=len(bulk)
    S=scale(row['scale'])
    ang=np.array(row['deterministic'])
    finite=full@S
    # Sum the cap corrections with the corresponding angular differences.
    # In particular [6,10,14] contains single-soft pieces as well as genuine
    # adjacent double-soft terms and is not the isolated J14.
    split=np.array([b['split']for b in bulk])
    groups=split[:,:,4:].reshape(n,3,3,4,5).sum((1,2))
    assert np.allclose(groups.sum(1)+ang,full,rtol=1e-11,atol=1e-7)
    assert np.allclose(full[:,:2],ang[:2],rtol=0,atol=1e-15)
    D=groups[:,0]-ref
    repl=full-D
    p=np.array([b['prefixes']for b in bulk])+ang
    inc=np.array([stats(finite-v@S)for v in p.transpose(1,0,2)])
    delta=finite-full[:,-1]
    peak=np.array([b['peak'][3][:3]for b in bulk])@S[2:]
    raw_peak=[b['peak'][2][2]for b in bulk]
    tag,nbit,seed,nb=row['blocks'][0]
    assert nb==n and len(row['blocks'])==1
    precision=load('precision_%s_%s_%d'%(tag,z,seed))
    assert precision['count']==n and precision['n']==nbit
    assert np.allclose(row['exchange_baseline'],exchange['old'],atol=1e-8,rtol=1e-10)
    assert abs(np.array(exchange['total'])@[1,2,4])<1e-7
    adj=row['H5']+exchange['shift'][2]
    assert abs(adj-((row['LC_H5']-row['FFF_3g']-2*row['FFA_3g'])/4+exchange['total'][2]))<1e-7
    var=row['sem']**2-row['exchange_covariance'][2][2]+exchange['covariance'][2][2]
    return dict(z=z,mode=bulk[0]['mode'],maps=bulk[0].get('maps'),blocks=row['blocks'],
          masks=[[j,j+4,j+8]for j in range(4,8)],
          energy_mean=groups.mean(0).tolist(),
          energy_SE_of_shifted=[stats(g@S)[1]for g in groups.transpose(1,0,2)],
          energy_covariance_of_shifted=covmean(groups@S).tolist(),
          prefix_powers=[nbit-j for j in (1,2,3)],
          full_minus_prefix=inc.tolist(),shifted_minus_raw=stats(delta),
          largest_point_per_block=peak.tolist(),largest_raw_per_block=raw_peak,
          largest_point_in_full=float(peak[np.argmax(abs(peak))]/n),
          largest_raw_in_full=float(max(raw_peak,key=abs)/n),
          precision_sample=precision['worst_unique']+precision['random_count'],
          precision_drift={k:v['largest_effect_if_single_point']for k,v in precision['comparisons'].items()},
          double_energy=dict(grid=grid,projection=ref.tolist(),mc_minus_projection=[stats(x)for x in D.T],
                   mc_minus_projection_scaled=stats(D@S),replacement_LC=stats(repl@S),
                   replacement_LC_raw=stats(repl[:,-1]),replacement_FAA_delta=-stats(D@S)[0]/4),
          after_exchange=dict(shift=exchange['shift'][2],FAA_H5=adj,FAA_total=adj+row['H3']+row['H4'],
                     FAA_SE=float(np.sqrt(var)),exchange_last_change=exchange['shift_last_change'][2]))

def run(outer=True):
    e=read('v20cmex_nine')
    rows=load('summary')
    pts=['0.25','0.5','0.75']
    if outer:
        ext=load('outer')
        pts.extend(map(str,ext['covariance']['angles']))
        rows.update(ext)
    p={z:audit(rows[z],e['points'][z])for z in pts}
    for z,f in p.items():
        a=f['double_energy']
        print(z,'replace',np.round(a['mc_minus_projection_scaled'],4),
              'peak',round(f['largest_point_in_full'],4),
              'energy se',np.round(f['energy_SE_of_shifted'],4),
              'post',np.round(list(f['after_exchange'].values()),4),flush=True)
    out=dict(source=['v20np5fa_summary','v20cmex_nine']+(['v20np5fa_outer']if outer else []),
        scope='Born dz, a_s^3. Sampling errors only. Same scrambled blocks for all paired differences.',
        warning='Endpoint replacement and scale shifts are diagnostic. H4 grid, grid drift of the lower colours and tail uncertainty are separate. The LC sums have no exchange term.',
        points=p)
    if outer:
        c=ext['covariance']
        a=[e['angles'].index(float(z))for z in c['angles']]
        idx=[3*i+j for i in a for j in range(3)]
        E=np.array(e['covariance'])[np.ix_(idx,idx)]
        C=np.array(c['H5'])-np.array(c['exchange'])+E
        T=np.kron(np.eye(len(a)),[[1,2,4]])
        assert np.allclose(T@C@T.T,c['LC'],atol=1e-6,rtol=1e-10)
        assert np.allclose(np.diag(C)[2::3],[p[str(z)]['after_exchange']['FAA_SE']**2 for z in c['angles']])
        out['outer_after_exchange']=dict(order=c['order'],H5_covariance=C.tolist(),exchange_covariance=E.tolist())
        save('checks',out)
    return out
if __name__=='__main__':run()
