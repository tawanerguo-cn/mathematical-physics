"""D4 fixed-angle convergence and endpoint diagnostics. Run from the project root."""
from pathlib import Path
import json,subprocess,sys
import numpy as np
from scipy.special import zeta
from v6rv_build import ROOT,BUILD
import v5d4_ct as ct

# Exact antenna integrals from v5d4_exact. Retain the v5 projection as a check.
def project(z,n):
    saved=ct.e31
    def e31(_):
        E=np.array([0.,0.,2/3,-8/9])
        F=np.array([0.,0.,58/9-2*np.pi**2/9,-3691/324+4*zeta(3)/3+31*np.pi**2/54])
        return E,F
    try:
        ct.e31=e31
        return ct.project(z,n)
    finally:
        ct.e31=saved

def rays():
    import io
    blob=subprocess.check_output([BUILD/'probes'])
    data=np.loadtxt(io.BytesIO(blob))
    assert data.shape==(432,8)
    assert np.isfinite(data).all()
    return {f'{y:.1g}':float(abs(data[data[:,4]==y,-1]).max()) for y in sorted(set(data[:,4]))}

def row(z,mode,rule):
    p=subprocess.check_output([BUILD/'quad',str(z),str(mode),*map(str,rule)])
    return np.array(list(map(float,p.split())))

def run(z,items,recorded=False):
    target=project(z,640)
    rows=[]
    def obtain(name,mode,rule):
        path=BUILD/name
        if recorded and path.exists() and path.stat().st_size:
            vals=np.loadtxt(path)
        else:
            vals=row(z,mode,rule)
            np.savetxt(path,vals[None])
        assert vals.shape==(4,) and np.isfinite(vals).all()
        return vals
    edges={'A':[],'B':[]}
    for name,mode,rule in items:
        vals=obtain(name,mode,rule)
        idx=int(mode in (1,3))
        group='AB'[idx]
        diff=vals-target[idx]
        if mode in (3,4):
            edges[group].append(dict(rule=rule,R=vals.tolist(),pole_delta=diff[:3].tolist()))
            continue
        label=('ZY'[idx] if z==.99 else 'TS'[idx])+str(rule[0])
        boundary=obtain(label,4-idx,rule)
        assert max(abs(vals[:3]-boundary[:3]))<1.e-9
        rows.append(dict(group=group,rule=rule,R=vals.tolist(),R_minus_CT=diff.tolist(),edge_finite=boundary[3],bulk_finite=vals[3]-boundary[3]))
        print(z,rows[-1],flush=True)
    mix=[(0,1),(0,2)] if z==.5 else [(0,3),(1,4),(2,5)]
    sums=[]
    for i,j in mix:
        eq=rows[i]['R_minus_CT'][3]+rows[j]['R_minus_CT'][3]
        AA=rows[i]['bulk_finite']+edges['A'][-1]['R'][3]-target[0,3]
        BB=rows[j]['bulk_finite']+edges['B'][-1]['R'][3]-target[1,3]
        sums.append(dict(row_indices=[i,j],same_rule=eq,A_fine_edge=AA,B_fine_edge=BB,fine_edge_sum=AA+BB))
    return dict(CT=target.tolist(),sums=sums,CT_v5_delta=(target-ct.project(z,640)).tolist(),CT_320_delta=(target-project(z,320)).tolist(),rows=rows,edges=edges)

G99=[
 ('E20',0,[20,-3,20,20,4,2,.65]),
 ('E22',0,[22,-3,22,18,4,2,1]),
 ('E24',0,[24,-3,24,18,3,2,.8]),
 ('F16',1,[16,-2,16,16,3,2,.65]),
 ('G18',1,[18,-2,18,16,4,2,1]),
 ('G20',1,[20,-2,20,16,3,2,.85]),
 ('Z32',4,[32,-3,32,32,4,2,1]),
 ('Z40',4,[40,-3,40,40,4,2,1]),
 ('H40',3,[40,-2,40,40,4,2,1]),
 ('H64',3,[64,-2,64,64,4,2,1])]
G50=[
 ('M14',0,[14,-3,14,14,4,2,1]),
 ('M12B',1,[12,-2,12,12,3,2,1]),
 ('M14B',1,[14,-2,14,14,3,2,1]),
 ('T28',4,[28,-3,28,28,4,2,1]),
 ('S40',3,[40,-2,40,40,4,2,1])]
if __name__=='__main__':
    reuse='--reuse' in sys.argv
    out=dict(normalization='D4 dz, Born, coefficient of a^3 (Nc-1/Nc) Nc nf at mu=Q',powers=[-3,-2,-1,0],rule_order=['nXY','mapXY','nr','nbeta','mapr','mapbeta','qXY'],rays=rays())
    for z,rows in [(.5,G50),(.99,G99)]:
        out[str(z)]=run(z,rows,reuse)
    (ROOT/'results/v6rv.json').write_text(json.dumps(out,indent=2)+'\n')
