"""Assemble the half-angle estimate. Error diagnostics do not bound the integration error."""
from v20virt_grid import root,np,json

def combine():
    p=root/'results'
    allruns=[]
    for n in [7,10,14,17]:
        path,=p.glob('v20virt_fg_%s_*.json'%n)
        r=json.loads(path.read_text(encoding='utf8'))
        y=np.sum(r['cells'],axis=0)-np.sum(r['ct'],axis=0)
        assert np.max(abs(y-r['H4']))<1.e-10 and r['z']==.5
        allruns.append(dict(source=path.name,n=r['n'],m=r['m'],exponents=r['ex'],H4=r['H4'],
                            repaired_azimuth_groups=sum(t['nfix']for t in r['checks'])))
    real=float([r['target']for r in json.loads((p/'v20virt_fff.json').read_text(encoding='utf8'))if r['z']==.5][-1])
    vals=np.array([r['H4']for r in allruns])
    W=np.diff(vals,axis=0)
    blocks=np.array([json.loads((p/r['source']).read_text(encoding='utf8'))['cells']for r in allruns])
    guard=json.loads((p/'v20virt_fguard.json').read_text(encoding='utf8'))
    out=dict(scope='H4 only. Born a^3 dz, stripped colours. Add to v20hard and finite RR remainder once.',
       z=.5,colors=['FFf','FAf','Fff'],runs=allruns,H4=vals[-1].tolist(),
       last_difference=W[-1].tolist(),max_last_two_differences=np.max(abs(W[-2:]),axis=0).tolist(),
       sum_cell_changes=np.sum(abs(blocks[-1]-blocks[-2]),axis=0).tolist(),
       max_sum_last_two_cell_changes=np.max(np.sum(abs(np.diff(blocks[-3:],axis=0)),axis=1),axis=0).tolist(),
       calibration=dict(Fff_reference=real,Fff_delta=float(vals[-1,-1]-real)),
       precision_test=dict(nodes=sum(t['count']for t in guard['checks']),
            sum_abs_weighted_quad_minus_extended=np.sum([r['sum_abs_weighted']for r in guard['checks']],axis=0).tolist()),
       warning='Differences are grid-stability diagnostics, not rigorous bounds or statistical errors. No extrapolation or fitting.')
    return out

if __name__=='__main__':
    t=combine()
    print(t)
    (root/'results/v20virt_faf.json').write_text(json.dumps(t,indent=1,allow_nan=False)+'\n',encoding='utf8')
