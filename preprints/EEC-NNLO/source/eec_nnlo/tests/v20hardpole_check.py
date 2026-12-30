"""Reproducible assembly and checks of the nine-angle bare-cut pole table."""
import argparse
import csv
from collections import defaultdict
import io
import json
from hashlib import sha256
import sympy as s
import numpy as np
from mpmath import mp

from v20hardpole import (read,RES,GPL,numeric,assemble,three,matrices,nf5,
                         POWERS,COLORS,CUTS,NF5,empty)
def num(x,n=43):return mp.nstr(x,n)
def fmt(q):return [[num(x)for x in row]for row in q]
def maximum(a):return max(map(abs,np.asarray(a,dtype=object).flat))
def scaled(a,b):
    assert np.shape(a)==np.shape(b),(np.shape(a),np.shape(b))
    return maximum((a-b)/(1+abs(b)))

def points(tag):
    return {str(k).ljust(4,'0'):v for k,v in read(tag)['points'].items()if k!='C'}

def source(final):
    w=RES/'v20fourw.json'
    if final or w.exists():return points('v20fourw')
    from v20fourw_pack import pack
    return pack(False)['points']

def verify_saved():
    from v20hardpole import evaluate
    doc=read('v20hardpole')
    assert tuple(doc['colors'])==COLORS and tuple(doc['powers'])==POWERS
    for f,v in doc['sha256'].items():
        assert sha256((RES/f).read_bytes()).hexdigest()==v,('changed data',f)
    with (RES/'v20hardpole.csv').open(encoding='utf8')as f:
        rows=list(csv.DictReader(f))
    by={(r['z'],r['color'],int(r['b_power'])):r for r in rows}
    assert len(by)==len(rows)==9*8*4
    with mp.workdps(55):
        for z,row in doc['points'].items():
            values=evaluate(z)
            assert maximum(sum(values.values()))<mp.mpf('1e-28')
            for cut,M in values.items():
                weighted=nf5(M)
                for a,v in zip(weighted,row['SU3_nf5'][cut]):
                    assert abs(a-mp.mpf(v))/(1+abs(a))<mp.mpf('1e-35')
                for i,c in enumerate([*COLORS,'SU3_nf5']):
                    for k,n in enumerate(POWERS):
                        a=weighted[k] if i==7 else M[i,k]
                        assert abs(a-mp.mpf(by[z,c,n][cut]))/(1+abs(a))<mp.mpf('6e-15')
    print('Verified 9 angles and',len(rows),'CSV rows')

def run(save):
    mp.dps=55
    src=source(save)
    basis=points('v20four_uv')
    vv=points('v20vv')
    rr=points('v19insert')
    ang=points('v20angpoints')
    direct=points('v20hardpole_rv')
    old=points('v12angles')
    other=points('v20four')
    v17=points('v17check')
    dbl=points('v17check_double')
    ff=points('v20hardff_raw')
    if save:assert set(src)==set(basis)==set(vv)==set(rr)==set(ang)==set(direct)and len(src)==9
    raw=read('v17audit')['formula']
    sym,log=s.symbols('z M')
    leading={k:s.lambdify((sym,log),s.sympify(v),'mpmath')for k,v in raw.items()}
    elt=read('v20hardpole_exact')['elementary']
    subs={s.Symbol(k):s.sympify(t)for k,t in elt['basis'].items()}
    high_angle={k:s.lambdify(s.symbols('z L M D'),
                  [[s.sympify(c).xreplace(subs)for c in r]for r in y],'mpmath',cse=True)
                for k,y in elt['cuts'].items()}
    with (RES/'singlet_pole_48.csv').open(encoding='utf8')as f:
        singlet={r['z'].ljust(4,'0'):-mp.mpf(r['RR_single_pole'])for r in csv.DictReader(f)}
    worst=defaultdict(lambda:mp.zero)
    table={}
    csv_out=io.StringIO(newline='')
    sheet=csv.writer(csv_out,lineterminator='\n')
    sheet.writerow(['z','color','b_power',*CUTS])
    for z in sorted(src):
        zv=mp.mpf(z)
        W=numeric(src[z]['raw'])
        X=numeric(basis[z]['raw'])
        V=numeric(vv[z]['total']).T[:,:4]
        q=three(z,28)
        p=assemble(W,X,q,V)
        R,D,U,T=(p[k]for k in CUTS)
        G,C,_=matrices(W,X)
        Gold,Cold,_=matrices(W,X,True)
        corr=G+C-Gold-Cold
        r3=q['rr3']+corr
        d3=q['rv3']-corr
        # Compare with the connected two-leg projections using the earlier
        # insertion. The old residual quadrature does not appear in this test.
        sign=np.array([1,-1,1,-1])
        cmp_r3=numeric(old[z]['rr_minus_insertion'])*sign
        cmp_d3=numeric(old[z]['rv_plus_insertion'])*sign
        # Entirely replace W and B4 by a separate real four-dimensional
        # integration, the connected three-body operators by the old ones.
        grid=numeric(other[z]['raw'])
        Ggrid,Cgrid,Ugrid=matrices(grid[:6],grid[6:],True)
        alt_rr=Ggrid+Cgrid
        alt_rv=-Ggrid-Cgrid-Ugrid
        alt_rr[:6]+=cmp_r3
        alt_rv[:6]+=cmp_d3
        # Alternative RR construction. It shares W only, with the collinear
        # finite differences from older NLO matching.
        R_alt=G.copy()
        R_alt[:5]+=numeric(rr[z]['D'])[:,:4]-numeric(rr[z]['O'])[:,:4]
        R_alt[:5,2:]+=numeric(ang[z]['pole_nlo'])
        # Raw 5-body angular integral at the highest pole of each color.
        high=[]
        for i,k in enumerate(COLORS[:5]):
            j=0 if i<3 else 1
            y=leading[k](zv,mp.log1p(-zv))*(-1)**j
            high.append(abs(R[i,j]-y)/(1+abs(y)))
        def measured(key):return numeric(ff[z][key]).sum(axis=0)[:2]
        rv0=numeric(direct[z]['value'])
        diagnostics={
          'all_cuts_log_dilog_top':max(scaled(p[k][:,:2],np.asarray(
                fn(zv,mp.log(zv),mp.log1p(-zv),mp.polylog(2,zv)),dtype=object))
                for k,fn in high_angle.items()),
          'closure_abs':maximum(R+D+U+T),
          'closure_3_abs':maximum(q['rr3']+q['rv3']+T),
          'W_exact_zeros_abs':max(maximum(W[3:,0]),maximum(W[5,:3])),
          'old_RR_3':scaled(r3[:6],cmp_r3),
          'old_RV_3':scaled(d3[:6],cmp_d3),
          'UV_archive':scaled(U[:6,1:],numeric(basis[z]['UV'])[:,:3]),
          'RR_v19_D_minus_O_plus_v20ang':scaled(R,R_alt),
          'RR_direct_raw_high':max(high),
          'RR_v17_top':scaled(R[:,:2],numeric(v17[z]['coeff'])*sign[:2]),
          'RR_v17_double':scaled(R[:,2],np.array([mp.mpf(t)for t in dbl[z]['value']],dtype=object)),
          'RV_bare_direct_top':scaled(D[:,:2],rv0[:,:2]),
          'RV_bare_direct_double':scaled(D[:,2],rv0[:,2]),
          'S_RR_singlet_angle':abs(R[6,3]-singlet[z])/(1+abs(singlet[z])),
          'Fff_RV_raw':scaled(D[5,2:],measured('bare_RV')),
          'Fff_UV_raw':scaled(U[5,2:],measured('four_UV')),
          'Fff_VV_direct':scaled(T[5,2:],measured('three_VV')),
          'RR_other_4D_grid_single':scaled(R[:,3],alt_rr[:,3]),
          'RV_other_4D_grid_single':scaled(D[:,3],alt_rv[:,3]),
          'UV_other_4D_grid_single':scaled(U[:,3],Ugrid[:,3]),
          'RR_v12_old_grid_single':scaled(R[:6,3],-numeric(old[z]['RR'])[:,3]),
          'RVren_v12_old_grid_single':scaled((D+U)[:6,3],-numeric(old[z]['RV'])[:,3]),
          'VV_v12':scaled(T[:6],numeric(old[z]['VV'])*sign)}
        for k,v in diagnostics.items():worst[k]=max(v,worst[k])
        # Algebraic zeros are imposed only for charge / flavor-absent terms,
        # with the raw W residual recorded above.
        assert not any(R[5])and not any(R[6,:3])and not any(D[6,:3])
        assert not any(U[0])and not any(U[6])and not any(T[6])
        assert not any(D[5,:2])and not any(T[5,:2])and not any(U[5,:2])
        values={k:fmt(v)for k,v in p.items()}
        sums={k:list(map(num,nf5(v)))for k,v in p.items()}
        for i,c in enumerate([*COLORS,'SU3_nf5']):
            for j,n in enumerate(POWERS):
                sheet.writerow([z,c,n,*[num(p[k][i,j]if i<7 else nf5(p[k])[j],15)for k in CUTS]])
        table[z]=dict(cuts=values,SU3_nf5=sums,three={k:fmt(v)for k,v in q.items()},
                      diagnostics={k:num(v,8)for k,v in diagnostics.items()},
                      W_source=src[z]['source'])
        print(z,'RR',num(diagnostics['RR_v19_D_minus_O_plus_v20ang'],5),
              'RV',num(diagnostics['RV_bare_direct_double'],5),'closure',num(diagnostics['closure_abs'],5),flush=True)
    print(json.dumps({k:num(v,7) for k,v in worst.items()},indent=1))
    if not save:return
    for k,v in worst.items():
        tol=('0.0005' if 'grid_single' in k else '3.e-6' if k.startswith('S_RR_') else
             '1.e-25' if k.startswith('closure') else '2.e-9')
        assert v<mp.mpf(tol),(k,v,tol)
    digest={f:sha256((RES/f).read_bytes()).hexdigest()for f in
            [GPL.name,'v20fourw.json','v20four_uv.json','v20vv.json','v20virt.json','v20hardpole_rv.json',
             'v20hardpole_exact.json']}
    info=dict(scope='Open dz. Born normalization. a=alpha_s/(2*pi), CDR, mu=Q, b=-epsilon. No contact terms. Color rows, pole columns.',
       cuts=dict(RR="Raw five-parton tree by unresolved factorization, g1 W, B4 and rr3.",
                 RV="Bare four-parton interference by soft and collinear factorization minus I4prime and UV. No RR/VV closure used.",
                 UV="Four-parton coupling renormalization +beta0 B4/b. Calculated from the raw measured B4 GPL.",
                 VV="Three-parton two-loop and one-loop square, including three-parton coupling renormalization."),
       colors=COLORS,powers=POWERS,SU3_nf5_weights=NF5,sha256=digest,
       precision='GPL truncations W and B4 have no rigorous propagation bound. Digits retained for reproduction only.',
       diagnostics='Unless ending in _abs: max |candidate-reference|/(1+|reference|). Closure shares I4prime and UV algebraically.',
       maximum={k:num(v,9)for k,v in worst.items()},points=table)
    (RES/'v20hardpole.json').write_text(json.dumps(info,indent=1)+'\n',encoding='utf8')
    (RES/'v20hardpole.csv').write_text(csv_out.getvalue(),encoding='utf8')
    verify_saved()
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--save',action='store_true')
    parser.add_argument('--verify-table',action='store_true')
    args=parser.parse_args()
    if args.verify_table:verify_saved()
    else:run(args.save)
