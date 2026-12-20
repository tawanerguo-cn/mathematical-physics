"""Independent numerical contacts from the open-angle nf^2 integral and global plus subtraction.
Uses PP and SS polylog formulae and the PS sector in two-dimensional quadrature after lambda IBP.
"""
from mpmath import mp
from pathlib import Path
import tempfile,subprocess,csv,json
import endpoints as ep
from ibp_pp import pp
from nlo_ss import components as ss

ROOT=Path(__file__).resolve().parents[1]
def cpp(exe,quad=False):
    flags=['-lquadmath'] if quad else ['-DPS_LONG']
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'src/endpoints_ps_quad.cpp'),'-o',exe]+flags,check=True)

def mixed(exe,points,n,p):
    inputs=''.join(mp.nstr(z,48)+','+mp.nstr(1-z,48)+'\n' for z in points)
    raw=subprocess.run([exe,str(n),str(p)],input=inputs,text=True,capture_output=True,check=True).stdout
    vals=[]
    for row,z in zip(csv.DictReader(raw.splitlines()),points,strict=True):
        assert mp.almosteq(mp.mpf(row['z']),z,rel_eps=mp.mpf('1e-46'))
        vals.append([mp.mpf(row[key]) for key in ('A_ps','B_ps','C_ps')])
    return vals

def grid(n,p):
    x,w=mp.gauss_quadrature(n,'legendre')
    points=[]
    for a,b in zip(x,w):
        t=(1+a)/2
        z=t**p/2
        weight=b*p*z/(2*t)
        points.extend([(z,weight),(1-z,weight)])
    return points

def constants(order):
    factor=ep.CF*ep.F**(order-1)
    val=lambda c:mp.mpf(str(c.coeff(factor).evalf(mp.dps)))
    c=list(map(val,ep.small(order)))
    d=list(map(val,ep.back(order)))
    csum=lambda a:sum((-1)**k*mp.factorial(k)*x for k,x in enumerate(a))
    offset=csum(c)-csum(d)
    return c,d,offset,val(ep.total(order)),val(ep.v1(order)),val(ep.v0(order)) if order<=2 else None

def contacts(exe,n,p,m,r):
    pts=grid(n,p)
    zvals=[z for z,w in pts]
    ps=mixed(exe,zvals,m,r)
    coeffs=[tuple(a+b+c for a,b,c in zip(pp(z),mid,(0,*ss(z)))) for z,mid in zip(zvals,ps)]
    report={}
    cp=json.loads((ROOT/'results/moments_exact.json').read_text())['total']
    for j in (1,2,3):
        c,d,offset,R,V1,V0=constants(j)
        forward=back=cp_num=0
        for (z,w),vals in zip(pts,coeffs):
            y=1-z
            f=vals[j-1]
            reg=f-mp.polyval(c[::-1],mp.log(z))/z-mp.polyval(d[::-1],mp.log(y))/y
            forward+=w*y*reg
            back+=w*z*reg
            cp_num+=w*6*z*y*f
        # Two distinct moments: infer each contact with no input from the other.
        v0=R/2+offset-forward
        v1=R/2-offset-back
        cp_ref=mp.mpf(cp[j-1]['decimal'])
        ans=dict(m_reg=forward+back,m_z_reg=back,v0=v0,v1=v1,
                 v0_delta=None if V0 is None else v0-V0,v1_delta=v1-V1,
                 C_parameter=cp_num,C_parameter_delta=cp_num-cp_ref)
        report[j]={k:None if v is None else mp.nstr(v,25) for k,v in ans.items()}
    return dict(n_z=n,p_z=p,n_ps=m,p_ps=r,coefficients=report)

def table():
    ztxt=(ROOT/'data/endpoints_ps_z.txt').read_text().split()
    points=list(map(mp.mpf,ztxt))
    with tempfile.TemporaryDirectory() as d:
        exe=str(Path(d)/'quad')
        cpp(exe,quad=True)
        lo=mixed(exe,points,76,7)
        hi=mixed(exe,points,104,7)
        cpp(exe)
        ld=mixed(exe,points,128,6)
    with (ROOT/'results/endpoints_ps.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow(['z','A_ps','B_ps','C_ps','abs_delta_C_Q104_Q76','abs_delta_C_Q104_L128'])
        for z,a,b,c in zip(ztxt,hi,lo,ld):
            w.writerow([z]+[mp.nstr(r,26) for r in a+[abs(a[2]-b[2]),abs(a[2]-c[2])]])

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--table',action='store_true')
    opts=p.parse_args()
    with mp.workdps(64):
        if opts.table:
            table()
            return
        data={'definition':'Order n stripped CF*(TF*nf)^(n-1), PS long double, PP SS mpmath, quadrature only. V0 and V1 inferred from independent (1-z) and z moments using R and plus coefficients. V0_delta is null for n=3 (no input).',
              'grids':[]}
        with tempfile.TemporaryDirectory() as d:
            exe=str(Path(d)/'ps')
            cpp(exe)
            for params in [(18,4,54,6),(30,5,78,7),(44,6,96,8),(64,7,126,8)]:
                row=contacts(exe,*params)
                print(params,row['coefficients'][3],flush=True)
                data['grids'].append(row)
                (ROOT/'results/endpoints_contact.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__': main()
