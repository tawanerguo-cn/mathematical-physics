"""Convergence checks for the two regulation powers at fixed open angles."""
from v20purefour import root,parts,poles,np,json,sys,time

path=root/'results'/'v20purefour.json'
jobs=[(.5,16,2,1,1e-15),(.5,20,2,1,1e-15),(.5,24,2,1,1e-15),(.5,28,2,1,1e-15),
      (.5,24,3,2,1e-13),(.5,28,3,1,1e-15),
      *[(z,n,2,1,1e-15) for z in (.1,.25,.75,.9)for n in (14,19)],
      (.9,20,2,-1,1e-15),(.9,24,2,-1,1e-15),(.75,22,2,-1,1e-15),
      (.5,32,3,1,1e-15),
      (.1,24,2,1,1e-15),(.25,24,2,1,1e-15),(.75,26,2,-1,1e-15),(.9,28,2,-1,1e-15)]


def run(commands=jobs):
    if path.exists():
        record=json.loads(path.read_text(encoding='utf8'))
    else:
        record=dict(scope='4D G_F tree with (rho1*rho2*s_ab**k)**nu in the open interval. Finite Legendre-Mellin sums.',
                    powers=list(range(-2,3)),k=[0,1],pairs=['qqbar','qg or qbar-g','gg'],points={})
    for z,n,m,az,tiny in commands:
        point=record['points'].setdefault(str(z),{})
        if not point:
            point.update(poles=[[str(u)for u in row]for row in poles(z)],estimates=[])
        pars=dict(n=n,mapping=m,az=az,tiny=tiny)
        rows=point['estimates']
        if any(r['config']==pars for r in rows):continue
        t=time.monotonic()
        vals=parts(z,n,m,az,tiny)
        total=vals.sum(axis=1)
        err=total[:,:2]-np.array(point['poles'],float)
        entry=dict(config=pars,series=total.tolist(),pairs=vals.tolist(),pole_difference=err.tolist())
        if rows:entry['change']=(total-np.array(rows[-1]['series'])).tolist()
        rows.append(entry)
        tmp=path.with_suffix('.new')
        tmp.write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
        tmp.replace(path)
        print(z,n,m,az,round(time.monotonic()-t,1),np.abs(err).max(),total[:,2:].tolist(),flush=True)
    return record


if __name__=='__main__':run()
