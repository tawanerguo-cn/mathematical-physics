"""External check via quadrature over the angular EEC.
Only uses the pre-existing endpoint project's independent 2-D PS quadrature."""
from endpoints_contact import ROOT,grid,mixed,cpp,pp,ss
from mpmath import mp
from pathlib import Path
import json, tempfile

def integrate(exe,n,p,m,q):
    points=grid(n,p)
    mid=mixed(exe,[v for v,_ in points],m,q)
    sectors={'PP':[pp(z) for z,w in points],'PS':mid,'SS':[(0,*ss(z)) for z,w in points]}
    vecs=[tuple(sum(col) for col in zip(a,b,c)) for a,b,c in zip(*sectors.values())]
    values={}
    parts={key:{} for key in sectors}
    for j in (0,1,2):
        obs=[mp.fsum(6*w*z**(1+j)*(1-z)*v[k] for (z,w),v in zip(points,vecs)) for k in range(3)]
        values[j]=list(map(lambda x:mp.nstr(x,30),obs))
        for key,seq in sectors.items():
            parts[key][j]=[mp.nstr(mp.fsum(6*w*z**(1+j)*(1-z)*v[k] for (z,w),v in zip(points,seq)),30) for k in range(3)]
    return dict(n_z=n,p_z=p,n_ps=m,p_ps=q,values=values,parts=parts)

def run():
    data=[]
    with tempfile.TemporaryDirectory() as d,mp.workdps(64):
        exe=str(Path(d)/'ps')
        cpp(exe)
        for args in [(24,5,64,6),(44,6,96,8),(64,7,126,8)]:
            obs=integrate(exe,*args)
            print(obs,flush=True)
            data.append(obs)
    (ROOT/'results/moments_higher_num.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':run()
