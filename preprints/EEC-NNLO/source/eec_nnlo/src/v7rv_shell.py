"""Extract A4 and sample low-cut shells with a randomized precision correction."""
import json,csv,hashlib
import numpy as np, ctypes as ct
from scipy.stats import qmc
from v6ab_build import ROOT,functions,blocks,fc
import subprocess as sp,sys,time
W=ROOT/'build/v7rv'
def build(mode):
    W.mkdir(parents=True,exist_ok=True)
    objs=[]
    for key,s in blocks(4):
        if key.startswith('LA34') or key in ('map','ants','aux'):pass
        elif key=='sub4':s=functions('Zqq/aversub2ZQ.f','VS1bcN2')
        elif key=='wrap':s=functions('Zqq/virtZQ.f','fLA34')
        elif key=='main4':
            s=s[:s.index('      ff2=')]+s[s.index('      r=0'):s.index('      r(4)')]+s[s.index('      call chan(0)'):s.index('      call chan(1)')]+'      end\n'+s[s.index('      subroutine ecuts'):]
            if mode==16:
                s=s.replace('subroutine calc(q,r)','subroutine calc128(q,r)').replace('call storemom(n,ppar)','call storemom(n,real(ppar,10))').replace('call storewt(x)','call storewt(real(x,10))')
                s+="""
      subroutine calc(q,r)
      real(10) q(4,5),r(9)
      real(16) p(4,5),s(9)
      p=q
      call calc128(p,s)
      r=s
      end
"""
        else: continue
        s=s.replace('3.141592653589793238d0','acos(-1d0)')
        if mode==10:s=s.replace('do i=140,1,-1','do i=66,1,-1')
        stem=key+str(mode)+'_'+hashlib.sha256(s.encode()).hexdigest()[:12]
        if not (W/(stem+'.o')).is_file():
            (W/(stem+'.f')).write_text(s)
            sp.run(fc()+['-O1','-ffixed-line-length-72','-fPIC','-freal-8-real-'+str(mode),'-freal-4-real-'+str(mode),'-march=native','-c',stem+'.f'],check=True,cwd=W)
        objs.append(stem+'.o')
    base=(ROOT/'src/v5c_moment.cpp').read_text().split('extern "C" void calc_')[0]
    old=(ROOT/'src/v6ab.cpp').read_text()
    base+=old[old.index('constexpr int J='):old.index('static void draw')]+old[old.index('static bool twirl'):old.index('// Rotate the four-particle recoil')]
    base+=(ROOT/'src/v7rv_shell.cpp').read_text()
    src='rv'+str(mode)
    (W/(src+'.cpp')).write_text(base)
    sp.run(['g++','-O3','-std=c++17','-DEXTENDED=1','-DNLEG=4','-fPIC','-shared','-Wl,-z,defs',src+'.cpp',*objs,'-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',src+'.so'],check=True,cwd=W)
def run(mode,seed,power,lo,hi):
    f=ct.CDLL(str(W/('rv%d.so'%mode))).run
    x=qmc.Sobol(d=6,seed=seed,bits=52).random_base2(power)
    y=np.zeros((len(x),13))
    T=time.monotonic()
    f(ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_int(lo),ct.c_int(hi))
    w=y[:,3]/len(x)
    print(mode,seed,'time',round(time.monotonic()-T,2),'mean',w.sum(),'err',np.linalg.norm(w),'peak',np.max(abs(w)),'frac',np.mean(w!=0), 'pairs',[w[y[:,1]==k].sum() for k in range(3)],flush=True)
    return x,y
def probe(seed):
    y=np.load(W/f'{seed}.npy');x=qmc.Sobol(d=6,seed=seed,bits=52).random_base2(14)
    n=len(y)
    scale=np.r_[1,[v*(1-v) for v in (.01,.05,.1,.25,.5,.75,.9,.95,.99)]]
    i0=np.arange(n)
    probs=np.zeros(n);index=np.zeros(n,dtype=bool)
    zmax=(abs(y[:,3:])*scale).max(1)
    for i in range(2):
      for pair in [0,1,2]:
        candidates=i0[(y[:,1]==pair)&(y[:,0]<(10.**(-6-i)))&(y[:,0]>(10.**(-7-i)))]
        if pair!=1:
          index[candidates[np.argsort(abs(y[candidates,3]))[-2:]]]=True
          index[candidates[np.argsort(zmax[candidates])[-2:]]]=True
        probs[candidates]=((6 if i==0 else 26) if pair==0 else 2 if pair==1 else 6)/len(candidates)
    probs[index]=1
    take=np.where(np.random.default_rng(seed+1035).random(n)<probs)[0]
    f=ct.CDLL(str(W/'rv16.so')).run
    z=np.zeros((len(take),13))
    xi=x[take];f(ct.c_int(len(take)),ct.c_void_p(xi.ctypes.data),ct.c_void_p(z.ctypes.data),ct.c_int(6),ct.c_int(8))
    corr=z[:,3:]-y[take,3:]
    weighted=corr/probs[take,None]/n
    print(seed,'n',len(take),'delta',weighted[:,0].sum(),'peak',np.max(abs(weighted[:,0])),'kwin',np.max(abs(weighted*scale)),flush=True)
    np.savez(W/f'p{seed}.npz',take=take,delta=weighted)

def reduce():
    from v7rv import OBS
    out=[]
    for seed in range(7550,7566):
        y=np.load(W/f'{seed}.npy')
        r=np.load(W/f'p{seed}.npz')
        raw=y[:,3:]/len(y)
        delta=np.zeros_like(raw)
        delta[r['take']]=r['delta']
        a=raw+delta
        if not np.isfinite(a).all():raise ArithmeticError('weighted shell')
        masks=[y[:,0]>1.e-7,y[:,0]<=1.e-7,np.ones(len(y),bool)]
        rec=dict(seed=seed,n=len(y),n_quad=len(r['take']))
        for name,x in [('raw',raw),('delta',delta),('A4',a)]:
            rec[name]=[x[m].sum(0).tolist() for m in masks]
        rec['max_abs']=[np.max(abs(a[m]),axis=0).tolist() for m in masks]
        rec['pair_I0']=[[float(a[m&(y[:,1]==k),0].sum()) for k in range(3)] for m in masks]
        rec['phase']=[float(y[m,2].mean()*np.mean(m)) for m in masks]
        out.append(rec)
    data=dict(columns=OBS[:10],channels=['qg','qqbar','gg'],shells=['7_to_6','8_to_7','8_to_6'],replicas=out)
    base=ROOT/'results/v7rv_shell'
    base.with_suffix('.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
    rows=[]
    for i,s in enumerate(data['shells']):
        for j,obs in enumerate(data['columns']):
            row=dict(shell=s,obs=obs)
            for tag in ('A4','raw','delta'):
                v=np.array([r[tag][i][j] for r in out])
                row[tag]=v.mean()
                row[tag+'_se']=v.std(ddof=1)/np.sqrt(len(out))
            row['peak']=max(r['max_abs'][i][j] for r in out)/len(out)
            rows.append(row)
            if obs=='I0': print(row)
    with base.with_suffix('.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def volume_bounds(a,b):
    """Bonferroni bounds for a < min s_ij < b in the four-body measure."""
    if not (0<a<b<.25):raise ValueError('0 < a < b < 1/4 required')
    def F(m):return m/2-m**3/6+m*m*(np.log(m)/2-.25)
    def G(m):return m*m*(-np.log(m)-2*np.log(2)+.5+m)
    x=6*(F(b)-F(a))
    return x-12*G(b)-3*b*b,x+12*G(a)+3*a*a

def low(recycle=False):
    """Low-statistics direct binary128 diagnostic on two further shells."""
    from v7rv import OBS
    if not recycle:build(16)
    records=[]
    for seed in range(7600,7616):
        if recycle:y=np.load(W/f'{seed}.npy')
        else:
            x,y=run(16,seed,9,8,10)
            np.save(W/f'{seed}.npy',y)
        if not np.isfinite(y).all():raise ArithmeticError('deep shell')
        masks=[y[:,0]>1e-9,y[:,0]<=1e-9,np.ones(len(y),bool)]
        a=y[:,3:]/len(y)
        records.append(dict(seed=seed,A4=[a[m].sum(0).tolist() for m in masks],
                 max_abs=[np.max(abs(a[m]),axis=0).tolist() for m in masks],
                 pair_I0=[[float(a[m&(y[:,1]==k),0].sum()) for k in range(3)] for m in masks]))
    z=np.array([r['A4'] for r in records])
    s=z.std(axis=0,ddof=1)/np.sqrt(len(records))
    peak=np.max([r['max_abs'] for r in records],axis=0)/len(records)
    data=dict(columns=OBS[:10],power=9,shells=['9_to_8','10_to_9','10_to_8'],
              precision='binary128 amplitude and map fed by extended phase space',
              mean=z.mean(0).tolist(),se=s.tolist(),peak=peak.tolist(),replicas=records)
    (ROOT/'results/v7rv_low.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
    print('deep shells I0, se, peak',np.column_stack((z.mean(0)[:,0],s[:,0],peak[:,0])))
if __name__=='__main__':
    if '--low' in sys.argv:
        low('--reduce-only' in sys.argv)
        sys.exit()
    if '--reduce-only' not in sys.argv:
        for mode in (10,16):build(mode)
        for seed in range(7550,7566):
            x,y=run(10,seed,14,6,8)
            np.save(W/f'{seed}.npy',y)
            probe(seed)
    reduce()
