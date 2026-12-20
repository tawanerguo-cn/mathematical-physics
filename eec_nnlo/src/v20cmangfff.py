"""C moment from fixed-angle quadratures, with no external fit input."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(890)
from functools import lru_cache
from math import factorial,log,exp,fsum
from pathlib import Path
import numpy as np
from mpmath import mp
from scipy.interpolate import CubicSpline,PchipInterpolator,Akima1DInterpolator
import json
P=Path(__file__).resolve().parents[1]/'results'
def get(stem):return json.loads((P/(stem+'.json')).read_text(encoding='utf8'))
def save(stem,d):
    p=P/(stem+'.json')
    tmp=p.with_suffix('.new')
    tmp.write_text(json.dumps(d,ensure_ascii=False,indent=1,allow_nan=False)+'\n',encoding='utf8')
    tmp.replace(p)
def origin():
    d=get('v20closed')['colors']['FFF']['decimal']
    return dict(small=list(map(float,d['small'])),back=list(map(float,d['back'])),
                regular=[float(d['mu0']),float(d['mu1'])])
def singular(z,small,back):
    x=np.asarray(z)
    poly=np.polynomial.polynomial.polyval
    return 6*((1-x)*poly(np.log(x),small)+x*poly(np.log1p(-x),back))
def exact(small,back):
    return 6*fsum((-1)**i*factorial(i)*(1-2.**(-i-1))*v for p in (small,back)for i,v in enumerate(p))
def direct():
    d=get('v20cm4')
    def val(k):return float(d['debit'][k][0].strip('[]').split()[0])
    h3=float(get('v20hard_c')['decimal']['FFF'])
    h4=d['H4']['FFF']
    gg=get('v20cmpure')['H5_3g']
    ex=get('v20cmex')['total'][0]
    return dict(H3=h3,H4=h4,H5=gg+ex,total=h3+h4+gg+ex,H5_3g=gg,H5_exchange=ex,
                soft=val('soft'),collinear=val('collinear'),H4_raw=h4+val('sum'))
def nine():
    arch=get('v20nine_FFF')
    assert arch['complete']and arch['exchange_corrected']
    q={}
    for key,d in arch['points'].items():
        z=float(key)
        data={k:d[k]for k in ['H3','H4','H5','H5_3g','H5_exchange','total']}
        if 'H4_levels'in d:ct=d['H4_levels']['ct']
        else:ct=[a[0]for a in get(f'v20vvrest_mom_{z}_6_4')['ct']]
        data.update(soft=ct[0],collinear=ct[1],H4_raw=data['H4']+sum(ct))
        q[z]=data
    return q
def sample_cov(z):
    a=get('v20nine_FFF')
    assert np.allclose(z,a['exchange_order'])
    c=np.array(a['exchange_covariance'])
    for part in a['GG_covariance']:
        ids=[list(z).index(float(x))for x in part['angles']]
        c[np.ix_(ids,ids)]+=part['covariance_of_mean']
    for i,zi in enumerate(z):
        if zi in (.25,.5,.75):
            c[i,i]+=a['points'][str(zi)]['diagnostic']['GG_stderr']**2
    se=np.array([a['points'][str(zi)]['diagnostic']['random_stderr']for zi in z])
    np.testing.assert_allclose(np.sqrt(np.diag(c)),se)
    return c

@lru_cache(None)
def tail(t,degree,chart):
    # Exact moments of u^k in u>=t under dz/du. In the log-odds chart
    # dz/du=exp(-u)/(1+exp(-u))^2. The split chart is 1/2 exp(-u).
    with mp.workdps(52):
        t=mp.mpf(t);e=mp.exp(-t)
        out=[]
        for k in range(degree+1):
            if chart=='split':
                q=e/2*mp.fsum(factorial(k)*t**j/factorial(j)for j in range(k+1))
            else:
                q=t**k*e/(1+e)-mp.fsum(factorial(k)*t**j/factorial(j)*mp.polylog(k-j,-e)for j in range(k))
            out.append(q)
        return out
def one_side(nodes,center,degree,enddegree,chart):
    a=list(nodes)
    n=len(a);w=np.zeros(n)
    with mp.workdps(50):
        for i in range(center,n):
            # Each block is a direct product rule on its nearest stencil.
            # On the last interval the actual integral runs to infinity.
            d=degree if i<n-1 else enddegree
            j=min(max(i-(d-1)//2,0),n-1-d)
            ids=list(range(j,j+d+1))
            t0=tail(float(a[i]),d,chart)
            t1=tail(float(a[i+1]),d,chart)if i<n-1 else [0]*(d+1)
            M=mp.matrix([x-y for x,y in zip(t0,t1)])
            V=mp.matrix([[mp.mpf(float(a[k]))**j for k in ids]for j in range(d+1)])
            b=mp.lu_solve(V,M)
            for k,q in zip(ids,b):w[k]+=float(q)
    assert abs(sum(w)-.5)<1e-10
    return w
def weights(z,degree=4,enddegree=3,chart='odds'):
    a=np.array(z);i=list(z).index(.5)
    if chart=='split':
        left=one_side(-np.log(2*a[:i+1][::-1]),0,degree,enddegree,chart)
        right=one_side(-np.log(2*(1-a[i:])),0,degree,enddegree,chart)
        return np.r_[left[::-1],np.zeros(len(a)-i-1)]+np.r_[np.zeros(i),right]
    t=np.log(a)-np.log1p(-a)
    u=one_side(t,i,degree,enddegree,chart)+one_side(-t[::-1],len(t)-1-i,degree,enddegree,chart)[::-1]
    assert abs(sum(u)-1)<1.e-10
    for j in range(min(degree,enddegree)+1):
        ref=float((1+(-1)**j)*tail(0,j,chart)[-1])
        assert abs(np.dot(u,t**j)-ref)<1.e-8
    return u

def extras(base,points):
    q={z:d.copy()for z,d in base.items()}
    info={}
    for z in points:
        prefix=f'v20cmangfff_{z}'
        f=max(P.glob(prefix+'_H4_*'),key=lambda a:[int(v)for v in a.stem.split('_')[-2:]])
        a=get(f.stem)
        w=6*z*(1-z)
        d=0.
        g=P/(prefix+f"_ex4_{a['orders'][-1]}.json")
        if g.exists():
            u=get(g.stem)
            assert abs(sum(u['old'])-a['faces'][4])*w<1.e-6
            d=u['weighted_shift']
        c1,c2=a['ct']
        q[z]=dict(H3=get(prefix+'_hard')['H3'],H4=a['H4']+d/w,
                  soft=c1,collinear=c2,H4_raw=a['H4']+d/w+c1+c2)
        info[str(z)]=dict(grid=f.name,weighted_shift=d,weighted_before=a['weighted'],weighted_after=a['weighted']+d,
                          face_grid_change=a['face_change'],quad_check=a['precision_change'])
    return q,info
def fourtests(data):
    # Coded separately from all direct reference numbers. No fit to any
    # cross section, including the direct C integral or exact debit.
    z=np.array(sorted(data))
    ref=direct()
    rows=[]
    for chart in ['odds','split']:
        for d in [3,4,5]:
            if chart=='split'and d>=min(sum(z<=.5),sum(z>=.5)):continue
            for e in ([2,3,4]if d==4 else[3]):
                row=angular(z,data,d,e,chart)
                vals=row['moments']
                row['diff']={k:v-ref[k] for k,v in vals.items() if k in ref}
                # Keep the exact three-body debit as an independent control.
                row['raw_minus_exact_debit']=vals['H4_raw']-ref['soft']-ref['collinear']
                np.testing.assert_allclose(vals['H4_raw'],vals['H4']+vals['soft']+vals['collinear'],atol=1.e-8)
                rows.append(row)
    return rows
def submoments(data,top):
    fixed=[]
    for q in [(0.0025,0.9975),(0.0025,0.9975,0.000625,0.999375)]:
        if any(not (P/f'v20cmangfff_{z}_hard.json').exists()for z in q):continue
        extra,info=extras(data,q)
        rows=fourtests(extra)
        main=next(d for d in rows if d['chart']=='odds'and d['degree']==4 and d['enddegree']==3)
        fixed.append(dict(points=info,angles=sorted(extra),rules=rows,selected=main))
        for r in rows:
            a=r['moments']
            print(len(extra),r['chart'],r['degree'],r['enddegree'],*[round(a[k],3)for k in ['H3','H4','soft','collinear']],round(r['raw_minus_exact_debit'],3))
    top['fixed_H4']=fixed
    if fixed:
        last=fixed[-1]['selected']['moments']
        for d in top['splines'][:3]:
            top['angular_indirect'].append(dict(rule=d['rule'],H3=last['H3'],H4=last['H4'],
                H5_by_difference=d['total']-last['H3']-last['H4'],total=d['total']))

def residual_tests(z,r,s,cov,grid):
    # Subtract the known singular density exactly. Remaining density
    # vanishes at both endpoints up to logarithms times z(1-z).
    w=6*z*(1-z)
    def diagnostic(weights):
        return dict(scramble_se=float(np.sqrt(weights@cov@weights)),grid_l1=float(abs(weights)@grid))
    rows=[]
    for remove in [(),(.01,.99),(.05,.95),(.1,.9),(.25,.75),(.5,)]:
        keep=[i for i,x in enumerate(z)if x not in remove]
        a=np.r_[0,z[keep],1]
        b=np.r_[0,r[keep],0]
        for mode,fn in [('cubic',CubicSpline),('PCHIP',PchipInterpolator),('Akima',Akima1DInterpolator)]:
            f=fn(a,b)
            val=f.integrate(0,1)+s
            row=dict(rule=mode,remove=remove,total=float(val))
            if remove:
                test=np.array(remove)
                local=np.array([r[list(z).index(t)]for t in remove])
                row['held_out_error']=(f(test)-local).tolist()
            if mode=='cubic':
                I=np.zeros((len(a),len(a)-2));I[1:-1]=np.eye(len(a)-2)
                wt=np.zeros(len(z));wt[keep]=CubicSpline(a,I).integrate(0,1)
                assert abs(s+wt@r-val)<1.e-9
                row.update(diagnostic(wt*w),weights=wt.tolist())
            rows.append(row)
    return rows
def angular(z,data,d,e,chart):
    weight=6*z*(1-z)
    beta=weights(z,d,e,chart)
    vals={k:float(beta@(weight*np.array([data[t][k]for t in z])))for k in data[z[0]]if all(k in data[t]for t in z)}
    return dict(chart=chart,degree=d,enddegree=e,angles=z.tolist(),weights=beta.tolist(),moments=vals)

def ordinary_response(z,orders=range(8)):
    # Additional regular small-angle data may be supplied independently.
    # If c_k are for C - P(log z)/z, subtract q_0 from c_0 first.
    from math import comb
    h=6*z*(1-z)
    U=np.zeros((len(z)+2,len(z)));U[1:-1]=np.eye(len(z))
    v=CubicSpline(np.r_[0,z,1],U).integrate(0,1)
    resp={}
    for m in orders:
        row=[]
        for k in range(6):
            exact_template=6*(-1)**k*factorial(k)*fsum((-1)**j*comb(m+1,j)/(2+j)**(k+1)for j in range(m+2))
            interpolated=v@(h*(1-z)**m*np.log(z)**k)
            row.append(float(exact_template-interpolated))
        resp[str(m)]=row
    return dict(columns='k=0..5',modifier='(1-z)^m log^k(z)',delta=resp,
                use='Add delta[m] dot r to the cubic total, where r is the ordinary small-z logarithmic polynomial of R. If input is the ordinary part of C after subtracting only P/z, first remove q0 from its constant. No n=0 input used to determine any measured values.')

def extension(coeff,mask=None):
    d=get('v20cmangfff')
    b=d['response']
    c=list(map(float,coeff))
    c[0]-=d['endpoints']['back'][0]
    return {m:d['splines'][0]['total']+float(np.dot(c,r[:len(c)])) for m,r in b['delta'].items() if mask is None or int(m)in mask}
def main():
    data=nine()
    z=np.array(sorted(data))
    ep=origin();p,q=ep['small'],ep['back']
    si=singular(z,p,q);S=exact(p,q)
    nw=6*z*(1-z)
    original=np.array([data[t]['total'] for t in z])
    r=nw*original-si
    ref=direct()
    grid=np.array([get('v20nine_FFF')['points'][str(x)]['diagnostic']['grid_change_l1']for x in z])
    cov=sample_cov(z)
    rows=residual_tests(z,r,S,cov,grid)
    out=dict(endpoints=ep,singular_C=S,angles=z.tolist(),weighted_singular=si.tolist(),weighted_remainder=r.tolist(),
             direct=ref,splines=rows,angles_only=[],fixed_H4=[],angular_indirect=[])
    print('direct',ref,'singular',S)
    for row in rows[:6]:print(row['rule'],row['remove'],row['total'],row.get('scramble_se'),row.get('grid_l1'))
    for chart in ('odds','split'):
        for d in range(2,5):
            for e in [d]if d!=4 else[2,3,4]:
                row=angular(z,data,d,e,chart)
                w=np.array(row['weights'])
                raw=row['moments']
                sub=S-w@si
                inc={'H3':raw['H3'],'H4':raw['H4'],'H5_minus_singular':raw['H5']+sub,'total':raw['total']+sub}
                row.update(regular_rule=inc,scramble_se=float(np.sqrt((w*nw)@cov@(w*nw))),grid_l1=float(abs(w*nw)@grid))
                out['angles_only'].append(row)
                print(chart,d,e,'raw',*[round(raw[k],3)for k in ['H3','H4','H5','total','soft','collinear']],'sub',*[round(inc[k],3)for k in ['H5_minus_singular','total']])
    out.update(response=ordinary_response(z),reference_sources=['v20hard_c.json','v20cm4.json','v20cmpure.json','v20cmex.json'],
               scope='Independent angular integration diagnostics. No fit to the raw C moments. Spline and endpoint quadratures do not give certified error bounds. H5_by_difference is the angular remainder after H3 and H4.',
               direct_H4_grid_diagnostic=get('v20cm4')['diagnostic']['FFF'])
    submoments(data,out)
    save('v20cmangfff',out)
    return out
if __name__=='__main__':main()
