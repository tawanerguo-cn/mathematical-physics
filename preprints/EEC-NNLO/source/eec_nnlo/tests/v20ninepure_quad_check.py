"""Audit crossed-current precision and local replay accounting on staged replicas."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure_exchange import setup,quadruple,get,put,np,ANGLES,DST
def replay(z):
    out=[]
    for f in DST.glob(f'v20ninepure_{z}_x_140_*.json'):
        a=get(f.name)
        b,k,seed,m=a['settings']
        rows=[get(f'v20ninepure_{z}_xr_140_{b}_{s}.json')for s in a['seeds']]
        old=np.array([row['tail']for row in rows])
        quad=quadruple(np.asarray([row['tail_node']for row in rows]),z,140,corrected=False)
        assert np.isfinite(quad).all()
        peaks=float(abs(old[:,0]-quad[:,0]).sum()/(k*2**b))
        hi=float(abs(quad[:,0]).max()/(k*2**b))
        ledger=[q for row in rows for q in row.get('quad_replay',[])]
        missed=[q for q in ledger if q['ld']is None]
        if ledger:
            nodes=np.array([q['node']for q in ledger])
            val=quadruple(nodes,z,140,corrected=False)
            assert np.array_equal(val,np.array([q['quad']for q in ledger]))
        delta=[abs(q['ld'][0]-q['quad'][0]) for q in ledger if q['ld']is not None]
        assert len(rows)==k
        y=np.array([row['partial']for row in rows])
        assert np.array_equal(y,a['local'])
        recalc=a['transfer']
        alt=y.mean(axis=0)+(np.array(recalc['H3'])+recalc['H4'])
        assert np.array_equal(alt,a['total_means'])
        stats=dict(power=b,seeds=len(rows),ledger=len(ledger),nonfinite_in_ld=len(missed),
                   nonfinite_nodes=missed,finite_replay_l1=sum(delta)/(k*2**b),
                   peak_fff_difference_l1=peaks,max_single_fff_node_in_mean=hi)
        out.append(stats)
        print(z,b,k,'quad',len(ledger),'nonfinite',len(missed),'change',peaks,'max',hi)
    return sorted(out,key=lambda q:q['power'])
def run():
    setup()
    d={str(z):replay(z)for z in ANGLES}
    put('v20ninepure_quad_check.json',d)
if __name__=='__main__':run()
