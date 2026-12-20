"""FAf C moment. Angle rule built from the measure only. No endpoint cuts."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20cmna_grid import ROOT,file,calculated,np,json,time,sys
from v20cmna_dalitz import read
import v20na as na
from mpmath import mp
import gzip,itertools
from functools import lru_cache
from math import fsum

out=ROOT/'results'
cache=out/'v20cmna_runs.json.gz'
target=out/'v20cmna.json'
new=(.0002,.9998)
other=(.2,.8)
axis=(.5,.25,.1,.05,.01,new[0])
keys=('PP','PG','PS','GS','SS')

@lru_cache(None)
def moments(n):
    with mp.workdps(54):
        # log(4^-s B(1-s,1-s)) = -s log 4 - log(1-2s) + gamma terms
        u=[mp.one]
        for k in range(1,n):
            u.append(mp.fsum((2**j+((2-2**j)*mp.zeta(j) if j>1 else -mp.log(4)))*u[k-j]for j in range(1,k+1))/k)
        return tuple(mp.factorial(k)*u[k]for k in range(n))

def rule(angles=axis):
    n=len(angles)
    with mp.workdps(54):
        z=[mp.mpf(str(q))for q in angles]
        x=[-mp.log(4*t*(1-t))for t in z]
        y=mp.matrix([[t**k for t in x]for k in range(n)])
        w=mp.lu_solve(y,mp.matrix(moments(n)))
        return dict(zip(angles,map(float,w)))

def enriched():
    # The extra moment of exp(-2 tau) = [4 z(1-z)]^2 is 8/15.
    a=axis+other[:1]
    with mp.workdps(50):
        z=[mp.mpf(str(t))for t in a]
        x=[-mp.log(4*t*(1-t)) for t in z]
        m=mp.matrix([[t**k for t in x]for k in range(6)]+[[(4*t*(1-t))**2 for t in z]])
        c=mp.lu_solve(m,mp.matrix([*moments(6),mp.mpf(8)/15]))
        assert min(c)>0
        return dict(zip(a,map(float,c)))

def comp(z):return round(1-z,9)
def terms(weights):
    return {t:c*(1 if z==.5 else .5)*6*t*comp(t)for z,c in weights.items()for t in sorted(set((z,comp(z))))}

def match(base,ps,sec):
    real=na.arranged(dict(base,PS=ps),{k:na.matrix(sec[k],k)for k in ('GS','SS')})
    return from_rows(real,base['S'])

def from_rows(real,soft):
    return {k:(np.asarray(real[k])-np.asarray(soft.get(k,0))) for k in keys}

def gather():
    ans={}
    for z in new:
        orders=dict(base=3,ps=3,sec=4,pg=5 if z==new[0]else 0)
        ans[str(z)]={j:[calculated(z,k,j)for k in range(n)]for j,n in orders.items()}
    ans['alternate']={str(z):calculated(z,0,'ps_alt')for z in (.1,.99)}
    ans['other']={str(z):[[calculated(z,k,j)for j in ('base','ps','sec')]for k in (0,1)]for z in other}
    ans['other_PS']={str(z):calculated(z,0,'ps_alt')for z in other}
    return ans

def rows(newdata):
    data=json.loads(gzip.decompress((out/'v20ninefa_runs.json.gz').read_bytes()))['runs']
    result={}
    for y,p in data.items():
        result[float(y)]=[match(g['base'],g['ps'],g['secondary'])for g in (p['lo'],p['hi'])]
        if y in newdata.get('alternate',{}):
            g=p['hi']
            hi=match(g['base'],newdata['alternate'][y],g['secondary'])
            result[float(y)][0]['PS']=result[float(y)][1]['PS']
            result[float(y)][1]=hi
    for y,p in read('v20na_three')['rows'].items():
        u=p['best']
        hi=from_rows(u['real'],u['soft'])
        lo={k:v.copy()for k,v in hi.items()}
        # The last two steps of the earlier convergence ladder change only PS.
        prev=read('v20na_refine_14')if y=='0.5'else read(f'v20na_z{int(4*float(y))}_4_1')['PS']
        lo['PS']=na.matrix([prev['pole'],prev['finite']],'PS')-np.array(u['soft']['PS'])
        assert abs(lo['PS'][1,-1]-hi['PS'][1,-1]-p['totals'][-2]+p['totals'][-1])<1.e-8
        result[float(y)]=[lo,hi]
    for y,q in newdata.items():
        if y in ('alternate','other','other_PS'):continue
        result[float(y)]=[]
        for i in (-2,-1):
            def get(s):return q[s][max(i,-len(q[s]))]
            base=dict(get('base'))
            if q.get('pg'):base['PG']=get('pg')['PG']
            result[float(y)].append(match(base,get('ps'),get('sec')))
    return result

def integrate(t,W,level):
    d=terms(W)
    return {k:sum(c*t[z][level][k]for z,c in d.items())for k in keys}

def estimate(s,ref):
    a=sum(s.values())
    e=a[1,:3]-[ref[f'R_minus_S_nu{k}']for k in (3,2,1)]
    ell=[0,-2,-4,-6,-8]
    h5=a[1,-1]+ref['shift']
    return dict(H5=h5,RS=a.tolist(),nu_residual=e.tolist(),
               shift_check=[[l,float(h5-l*e[2]+.5*l*l*e[1]-l**3/6*e[0])] for l in ell],
               pieces={k:v[1,-1]for k,v in s.items()})

def diagnostics(data):
    t=rows(data)
    ref=read('v20cmna_dalitz')['decimal']
    W=rule()
    assert min(W.values())>0
    hi,lo=[estimate(integrate(t,W,i),ref)for i in (1,0)]
    detail={z:[terms(W)[z]*sum(a.values())[1,-1]for a in t[z]]for z in t}
    changes={z:{k:terms(W)[z]*(t[z][1][k]-t[z][0][k])[1,-1]for k in keys}for z in t}
    L1=fsum(abs(v)for j in changes.values()for v in j.values())
    trials=[]
    for n in (4,5):
        for a in itertools.combinations(axis,n):
            w=rule(a)
            if sum(abs(k)for k in w.values())>1.12:continue
            e=estimate(integrate(t,w,1),ref)
            trials.append(dict(weights=w,H5=e['H5'],nu_residual=e['nu_residual']))
    sensitivity=max(abs(v-hi['H5'])for l,v in hi['shift_check'])
    ctrl=read('v20cmna_controls')
    grid_poles={z:w*(sum(t[z][1].values())[1,:3]-ctrl['points'][str(z)][3:])for z,w in terms(W).items()}
    ext=[u['H5']for u in trials]
    angle=max(abs(q-hi['H5'])for q in ext)
    check={}
    if 'other'in data:
        extra={float(z):[match(*p)for p in L]for z,L in data['other'].items()}
        ew=enriched()
        h,l=[estimate(integrate({**t,**extra},ew,i),ref)for i in (1,0)]
        check=dict(weights=ew,fine=h,coarse=l,change=h['H5']-hi['H5'])
        angle=max(angle,abs(check['change']))
        if 'other_PS'in data:
            for y,v in data['other_PS'].items():
                z=float(y)
                base,_,sec=data['other'][y][1]
                extra[z][1]=match(base,v,sec)
            alt=estimate(integrate({**t,**extra},ew,1),ref)
            check.update(alternate_PS=alt,alternate_change=alt['H5']-hi['H5'])
            angle=max(angle,abs(check['alternate_change']))
    H3=float(read('v20hard_c')['decimal']['FAf'])
    four=read('v20cm4')
    H4=four['H4']['FAf']
    d4=four['diagnostic']['FAf']
    d5=max(L1,sensitivity,angle)
    changes4={four[k]:four['runs'][four[k]]['H4'][4]for k in ('primary','previous','cross')}
    compare=[lo['H5'],hi['H5'],*ext]
    if check:compare.extend([check[k]['H5']for k in ('coarse','fine')])
    if 'alternate_PS'in check:compare.append(check['alternate_PS']['H5'])
    envelope=sorted(H3+h+v for h in changes4.values()for v in compare)
    return dict(moment='6 z(1-z), Born dz, a^3, a=alpha_s(Q)/(2*pi), FAf stripped.',
        total=H3+H4+hi['H5'],H3=H3,H4=H4,H5=hi['H5'],diagnostic=d4+d5,
        H4_source='v20cm4.json',H4_runs=changes4,H4_diagnostic=d4,
        combination_range=[envelope[0],envelope[-1]],weights=W,weighted_nodes=terms(W),shift=ref['shift'],
        fine=hi,coarse=lo,contributions=detail,grid_changes=changes,grid_variation=L1,
        log_sensitivity=sensitivity,alternate_rules=trials,alternate_range=[min(ext),max(ext)],
        grid_nu_errors={z:e.tolist()for z,e in grid_poles.items()},control_errors=ctrl['rules'][0]['deviation'],
        H5_diagnostic=d5,alternate_PS=list(data.get('alternate',{})),enriched=check,
        scope='Open-angle C moment. Diagnostics measure numerical sensitivity, not confidence intervals or rigorous bounds.')
def save(path,payload):
    tmp=path.with_suffix(path.suffix+'.new')
    tmp.write_bytes(payload)
    tmp.replace(path)

if __name__=='__main__':
    data=gather()if '--pack'in sys.argv else json.loads(gzip.decompress(cache.read_bytes()))
    ans=diagnostics(data)
    print('FAf C',*(ans[t]for t in ('H3','H4','H5','total')),'diagnostic',ans['diagnostic'])
    print('nu residual',ans['fine']['nu_residual'],'grid and shift changes',ans['grid_variation'],ans['log_sensitivity'])
    print('alternative H5',ans['alternate_range'],'13-node PS shift',ans['enriched'].get('alternate_change'))
    if '--pack'in sys.argv:save(cache,gzip.compress(json.dumps(data,allow_nan=False).encode(),mtime=0))
    save(target,(json.dumps(ans,indent=1,ensure_ascii=False,allow_nan=False)+'\n').encode('utf8'))

