"""Recombine the C moment of the diagonal five-parton hard matching coefficient."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_bulk import *
from v20cmlc import calc as terms
from pathlib import Path

def stats(z):
    a=np.array(z)
    return np.mean(a,0),np.std(a,axis=0,ddof=1)/np.sqrt(len(a))

def table(grid,blocks):
    base=np.array(grid['sum'])
    out=[];seen=set()
    for tag,s,n in blocks:
        rows=[load('v20cmlc_%s_%d'%(tag,i))for i in range(s,s+n)]
        assert all(v['tag']==tag and v['seed']==j for v,j in zip(rows,range(s,s+n)))
        assert not seen.intersection(range(s,s+n));seen.update(range(s,s+n))
        U=np.array([v['uncorrected']for v in rows])
        K=np.array([v['control']for v in rows]);A=U+K+base
        L=np.array([v['prefixes']for v in rows])+K[:,None,:]+base
        m=rows[0]
        params={k:m[k]for k in ('n','mode','hard','ang','root','pr','px','tail','tiny')}
        assert all(all(v[k]==r for k,r in params.items())for v in rows)
        obs={str(d):list(map(float,stats(A@mult(d))))for d in (0,6,12,16,18,20,24)}
        peak=max(float(abs(np.array(v['peak'])@mult(18)).max())for v in rows)
        out.append(dict(tag=tag,first=s,count=n,settings=params,total_points=n*2**m['n'],
                        mean=A.mean(0).tolist(),se=stats(A)[1].tolist(),raw_bulk=U.mean(0).tolist(),analytic_soft=m['control'],
                        scales=obs,prefix18=[list(map(float,stats(B@mult(18))))for B in L.transpose(1,0,2)],
                        peak18=peak,replicas=A.tolist(),seconds=sum(x['seconds']for x in rows)))
    return out
def combine(rows):
    w=np.array([v['total_points']for v in rows],float);w/=w.sum()
    def obs(args):
        a=np.array(list(args))
        return float(w@a[:,0]),float(np.linalg.norm(w*a[:,1]))
    scales={str(d):obs(v['scales'][str(d)]for v in rows)for d in (0,6,12,16,18,20,24)}
    return dict(weights=w.tolist(),total_points=sum(x['total_points']for x in rows),
                H5=scales['18'][0],se=scales['18'][1],scales=scales,
                poles_and_finite=[obs([(r['mean'][j],r['se'][j])for r in rows])for j in range(5)],
                prefix18=[obs([r['prefix18'][j]for r in rows])for j in range(3)])
def summary(key,groups,control=()):
    labels=['13_18_14_12_0','16_18_14_0_0','16_22_18_12_0','20_24_20_14_0',key]
    grids={q:load('v20cmlc_four_'+q)for q in labels}
    chosen=grids[key]
    order=['minusS','minusC4','O_minus_D','minusC3','disjoint','minus2Kq','minusKg','pairQ','pairG','triQ','triG','minusXY']
    shape0=terms(np.array(chosen['series']),'v20np5fa_shapeneutral_22_2_1e-16')
    d=np.array(chosen['sum'])-shape0['sum']
    delta={}
    for name,q in grids.items():
        x=np.array(q['sum'])
        delta[name]=dict(series=x.tolist(),projection18=float(x@mult(18)),
                         change18=float((x-chosen['sum'])@mult(18)),
                         L1projection18=float(sum(abs((np.array(q[t])-chosen[t])@mult(18))for t in order)),
                         worst_G=[float(k)for k in np.max(abs(np.array(q['poles'])),0)])
    rows=table(chosen,groups)
    result=dict(scope='Born, coefficient of (alpha_s/(2*pi))^3 in 6 integral z(1-z) H5 dz. FFF+2FFA+4FAA only.',
         powers=list(range(-4,1)),definition='Mellin regulator nu. Reweight the entire sum by exp(18*nu).',
         warning='se is independent-scramble scatter, not a certified bound. Grid motion and tail diagnostics are separate.',
         related_files=['v20cmlc_diagnostics.json','v20cmlc_tree.json','v20cmlc_soft.json','v20cmlc_check.json'],
         central_grid=key,deterministic=delta,shape32_minus_22_projection18=float(d@mult(18)),terms={t:chosen[t]for t in order},
         blocks=rows,estimate=combine(rows),unreduced_check=table(chosen,control))
    return result
if __name__=='__main__':
    groups=[('runA',69500,5),('runB',69600,5),('runC',69700,8)]
    check=[('raw',69800,5)]
    key='24_22_18_12_0'
    r=summary(key,groups,check)
    print('estimate',r['estimate'],'grids',r['deterministic'],flush=True)
    save('summary',r)

