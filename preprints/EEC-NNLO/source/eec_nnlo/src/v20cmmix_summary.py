"""Assemble the C-parameter moment in the stripped FFA H5 three-gluon cut."""
from v20cmmix import *
def run():
    alpha='v20cmmix_counter_18_15_32';lower='v20cmmix_counter_11_11_22'
    endpoint='v20cmmix_endpoint'
    a=read(alpha);b=read(lower);e=read(endpoint)
    def vals(w,key):return np.array(w[key])
    def delta(k):return vals(a,k)[-1]-vals(b,k)[-1]
    net=vals(a,'match')+vals(e,'R')
    low=vals(b,'match')+vals(e,'lower_n')
    det=dict(net_fine=net.tolist(),net_coarse=low.tolist(),last_change=(net-low).tolist(),
              shifts={k:delta(k)for k in ['ap','resolved','counter','negS_g']})
    groups={}
    for name in ['v20cmmix_I_18_671029_124','v20cmmix_I_18_856311_1020','v20cmmix_I_17_138221_14']:
        obj=read(name)
        assert len(obj['rows'])==8
        x=np.array([q['value']for q in obj['rows']])
        peak=np.array([q['peak']for q in obj['rows']])
        check=np.array([q['peak_recheck']for q in obj['rows']])
        assert abs(x.std(ddof=1)/len(x)**.5-obj['se'])<1e-11
        assert abs(x.mean()-obj['mean'])<1e-11
        groups[name]=dict(I=obj['mean'],H5_3g=obj['mean']+net[-1],se=obj['se'],max_node_shift=max(abs(peak)),
             max_precision_delta=max(abs(check-peak)),config=obj['config'],replicas=(x+net[-1]).tolist())
    q,r,s=groups.values()
    estimate=(q['H5_3g']+r['H5_3g'])/2
    se=np.hypot(q['se'],r['se'])/2

    d0=read('v20cmmix_agg_17_245639_1')['blocks']
    direct={}
    for block,ref in [('inactive',vals(a,'resolved')),('endpoint',vals(e,'R')),('direct',np.r_[np.zeros(4),estimate])]:
        t=d0[block]
        shift=vals(t,'mean')-ref;mse=vals(t,'se')
        if block=='direct':mse[-1]=np.hypot(mse[-1],se)
        z=np.divide(shift,mse,out=np.zeros(5),where=mse>0)
        direct[block]=dict(**t,reference=ref.tolist(),shift=shift.tolist(),over_se=z.tolist())
    out=dict(scope='6 int_0^1 z(1-z) H5_3g(z) dz, C_F^2 C_A stripped Born coefficient a_s^3. Excludes identical exchange, H3 and H4.',
        H5_3g=estimate,stderr=se,I=estimate-net[-1],net=net[-1],
        warning='Equal mean of the two independent n=18 maps. Standard error estimates scramble variation only, not grid or rare-event error.',
        powers=[-4,-3,-2,-1,0],sources=[alpha,lower,endpoint,'v20cmmix_agg_17_245639_1'],
        grids=det,scrambles=groups,checks=direct,
        maps_difference=q['H5_3g']-r['H5_3g'],maps_gap_se=(q['H5_3g']-r['H5_3g'])/(2*se),
        reference17_gap_se=(s['H5_3g']-estimate)/np.hypot(s['se'],se))
    print(estimate,se,out['I'],net,low);print(out['maps_gap_se'],out['reference17_gap_se'])
    print(direct)
    return out
if __name__=='__main__':save('v20cmmix_summary',run())
