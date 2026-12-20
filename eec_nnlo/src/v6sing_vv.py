"""Direct Dalitz quadrature of both singlet three-parton terms."""
import ctypes as ct,itertools,time
import mpmath as m
from v6sing import root,work,project,np,json,subprocess
from reference_vv import LD,ThreeBody
from reference_vv_mom import mesh
from amplitude_ggg import protected_h
def reference():
    import hashlib,tarfile,os,shlex
    path=root/'refs/reference/vv_real8.so'
    if path.exists():return path
    archive=root/'refs/reference/eerad.tar.gz'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=='1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb'
    path=work/'vv_real8.so'
    if not path.exists():
        with tarfile.open(archive) as tar:
            for name in ('src/core/hplog.f','src/core/tdhpl.f','src/Zqq/vvirtZQ.f'):
                member,=[m for m in tar.getmembers() if m.name.endswith('/'+name)]
                (work/name.split('/')[-1]).write_bytes(tar.extractfile(member).read())
        cmd=shlex.split(os.getenv('FC','gfortran'))+['-O3','-fno-automatic','-cpp','-fPIC']
        subprocess.run(cmd+['-c','hplog.f','tdhpl.f'],cwd=work,check=True)
        subprocess.run(cmd+['-shared','-fdefault-real-8','-fdefault-double-8','-o',str(path),'hplog.o','tdhpl.o','vvirtZQ.f'],cwd=work,check=True)
    return path

def vv(n,end,tail,channels=('qqg','ggg')):
    amp=ThreeBody(reference())
    def g20(y,z):
        vals=[ct.c_double() for _ in range(7)]
        amp.functions[0](ct.c_double(float(y)),ct.c_double(float(z)),*vals)
        return -vals[6].value
    m.mp.dps=30
    grid=mesh(n,end,tail)
    if end==15:
        # Smooth log cutoff tail replaced by 1-node Laguerre in each coordinate.
        grid=[(a*np.exp(-LD(d)),w*np.exp(-LD(d))) for d in (0,5,10)
              for a,w in mesh(n,5,1)[:-1]]+[(np.exp(-LD(16)),np.exp(-LD(15)))]
    out={k:np.zeros(11,dtype=LD) for k in channels}
    for a,wa in grid:
        for b,wb in grid:
            big=1/(1+a+a*b)
            inv=np.array([big,a*big,a*b*big])
            prod=np.prod(inv)
            xi=np.array([inv[1]+inv[2],inv[0]+inv[2],inv[0]+inv[1]])
            t=np.log(inv**2/prod)
            w=np.prod(xi)/xi/2
            row=np.r_[1,2*prod/np.prod(xi),w@project(t)]*(a*big**3*wa*wb)
            if 'qqg' in out:out['qqg']+=row*sum(g20(y,z) for y,z in itertools.permutations(inv,2))/4
            if 'ggg' in out:
                x,y,w=[m.mpf(str(j)) for j in inv]
                out['ggg']+=row*LD(str(protected_h(x,y,w)))/8
    assert all(np.isfinite(v).all() for v in out.values())
    return {k:np.asarray(v,float).tolist() for k,v in out.items()}

if __name__=='__main__':
    t=time.monotonic()
    with (root/'data/v6sing_vv.jsonl').open('w') as stream:
        for n,end,tail in [(20,7,4),(28,7,4),(36,7,4),(36,8,4),(18,15,1)]:
            vals=vv(n,end,tail)
            print(n,end,tail,time.monotonic()-t,vals,flush=True)
            print(json.dumps(dict(n=n,end=end,tail=tail,vals=vals)),file=stream,flush=True)
