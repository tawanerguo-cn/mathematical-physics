"""Common-cut projection after the v11a remap, with spectator-averaged spin."""
from v18a import ROOT,WORK,np,ct,Pool,json,CUT,qmc
from v18a import build,trial
if __name__=='__main__':
    build(True)
    power=15;seeds=list(range(18301,18313))
    with Pool(3)as pool:arr=pool.starmap(trial,[(seed,power,True)for seed in seeds])
    v,peak=map(np.array,zip(*arr))
    res=dict(cuts=CUT.tolist(),power=power,seeds=seeds,scope='v11a pre-cut repair, orbit spin and two involutions, first six I0 and final three Cpar at SU3',columns=['A5','B5','A5_W','B5_W','A5_P','B5_P','Rs_plus_P','Ws_minus_P','A5B5'],values=v.tolist(),peak=peak.tolist())
    (ROOT/'results/v18a_repair.json').write_text(json.dumps(res)+'\n')
    print(v.mean(0),v.std(0,ddof=1)/np.sqrt(len(v)))
