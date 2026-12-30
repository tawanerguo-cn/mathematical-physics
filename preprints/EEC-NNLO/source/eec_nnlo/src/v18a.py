"""All real and nested subtraction callbacks plus the homothetic projection."""
from v18a_d import ROOT,WORK,CUT,ct,json,qmc,Pool,sp,np
from v6ab_build import blocks,fc
import hashlib
def build(repaired=False):
    stemlib="abfix" if repaired else "ab"
    WORK.mkdir(exist_ok=True)
    obj=[]
    for tag,src in blocks(5):
        if repaired and tag=='ants':
            from v11a_build import patch
            src=patch(src,'ants')
        if tag=='sub5':
            pat='wtsub = wtsub + wtsoft'
            assert src.count(pat)==7
            src=src.replace(pat,'call addws(wtplot*wtsoft)\n         '+pat)
        src=src.replace('3.141592653589793238d0','acos(-1d0)').replace('do i=140,1,-1','do i=66,1,-1')
        flags=['-ffixed-line-length-72','-O1','-march=native','-fPIC','-fno-math-errno','-freal-8-real-10','-freal-4-real-10']
        stem=tag+'_'+hashlib.sha256((src+str(flags)).encode()).hexdigest()[:12]
        o=stem+'.o'
        if (ROOT/'build/v6ab'/o).is_file():obj.append(str(ROOT/'build/v6ab'/o));continue
        (WORK/(stem+'.f')).write_text(src)
        sp.run(fc()+flags+['-c',stem+'.f'],cwd=WORK,check=True)
        obj.append(o)
    base=(ROOT/'src/v5c_moment.cpp').read_text().split('static vector<History> histories')[0].replace('extern "C" void calc_(int*,V*,Real*);','')
    base+=(ROOT/'src/v6ab.cpp').read_text().split('static void smooth')[0]
    base=base[:base.index('  double x=T*log')]+ ' }\n}\n'+base[base.index('static bool diag'):]
    if repaired:
        spin=(ROOT/'src/v7a_spin.hpp').read_text().split('extern "C" void probe')[0]
        spin=spin.replace('if(cuts){','Real ms=min({s[i][j],s[i][k],s[i][l],s[j][k],s[j][l],s[k][l]}); if(cuts && h>=ms*ms){')
        base+=spin+(ROOT/'src/v18a.cpp').read_text().replace('r[0]=o[0];','r[0]=o[0]+Spin(p,1).u;')
        base=base.replace('1.e-7,1.e-6,1.e-5,1.e-4,1.e-3','1.e-9,1.e-8,1.e-7,1.e-6,1.e-5,1.e-4,1.e-3')
        base=base.replace('extern "C" void run18','static void folded(event p,Real*r){value(p,r);if(image(p)){Real v[6];value(p,v);for(int i=0;i<6;i+=2)r[i]=(r[i]+v[i])/2;}}\nextern "C" void run18')
        base=base.replace('value(p,val);','folded(p,val);').replace('value(p,alt);','folded(p,alt);')
    else:
        base+=(ROOT/'src/v18a.cpp').read_text()
    (WORK/(stemlib+'.cpp')).write_text(base)
    sp.run(['g++','-O3','-march=native','-shared','-fPIC','-std=c++17','-Wl,-z,defs','-DEXTENDED=1','-DNLEG=5',(stemlib+'.cpp'),*obj,'-l:libgfortran.so.5','-l:libquadmath.so.0','-o',stemlib+'.so'],cwd=WORK,check=True)
def sample(x,repaired=False):
    lib=ct.CDLL(str(WORK/('abfix.so' if repaired else 'ab.so')));y=np.zeros((len(x),8))
    lib.run18(len(x),ct.c_double(CUT[0]),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data))
    assert np.isfinite(y).all()
    return y
def point(p,repaired=False):
    p=np.ascontiguousarray(p,dtype=np.longdouble)
    y=np.zeros(6,dtype=np.longdouble)
    ct.CDLL(str(WORK/('abfix.so' if repaired else 'ab.so'))).pt18(ct.c_void_p(p.ctypes.data),ct.c_void_p(y.ctypes.data))
    return y
def trial(seed,power=16,repaired=False):
    g=qmc.Sobol(9,bits=52,seed=seed)
    N=2**power;v=0;peak=0
    for it in range(0,N,4096):
        x=sample(g.random(4096),repaired)
        a,b,w,u,p,q=x[:,2:].T
        r=72*(a-w+p)+8*(b-u+q);d=72*(w-p)+8*(u-q)
        y=np.column_stack([a,b,w,u,p,q,r,d,r+d])
        v+=np.array([y[x[:,0]>c].sum(0)for c in CUT])/N
        peak=np.maximum(peak,np.array([abs(y[x[:,0]>c]).max(0)for c in CUT])/N)
    print(seed,v[:,6].round(1),v[:,7].round(1),peak[:,6].round(1),flush=True)
    return v,peak
if __name__=='__main__':
    build()
    power=16;seeds=list(range(18301,18313))
    with Pool(3)as pool:arr=pool.starmap(trial,[(seed,power,False)for seed in seeds])
    v,peak=map(np.array,zip(*arr))
    res=dict(cuts=CUT.tolist(),power=power,seeds=seeds,scope='common ten-edge cut, first six I0 and final three Cpar at SU3',columns=['A5','B5','A5_W','B5_W','A5_P','B5_P','Rs_plus_P','Ws_minus_P','A5B5'],values=v.tolist(),peak=peak.tolist())
    (ROOT/'results/v18a.json').write_text(json.dumps(res)+'\n')
    print(v.mean(0),v.std(0,ddof=1)/np.sqrt(len(v)))
