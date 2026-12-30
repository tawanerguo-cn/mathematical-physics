from v6angle import *
from v6join import get,put,R
def stat(x):return x.mean(0),x.std(0,ddof=1)/len(x)**.5
def data(k):
    main=read('data/v6mis.jsonl' if k=='mix6' else 'data/v6angle_'+k+'.jsonl')
    x=np.array([t['avg'] for t in main])
    if k=='c4':
        add=read('data/v6angle_add4.jsonl')
        assert all((r['seed'],r['power'],r['near'])==(s['seed'],s['power'],s['near']) for r,s in zip(main,add,strict=True))
        x[:,:54]+=np.array([t['avg'][:54] for t in add])
    return x
def assemble():
    d=[data(k) for k in ('free','c4','c5','c6','mix6')]
    free,cut4,cut5,cut6,mix6=[stat(x) for x in d]
    diff=stat(d[2]-d[1])
    rv=json.loads((R/'v6rv.json').read_text())
    rows=[]
    for i,w in enumerate(get('EEC_NNLO_v5')):
        z=float(w['z'])
        A=float(w['D3_point']);B=float(w['D4_point']);delta=float(w['D4_high_minus_n12'])
        method='v5'
        if str(z) in rv:
            a=[q['fine_edge_sum'] for q in rv[str(z)]['sums']]
            B=a[-1];delta=a[-1]-a[-2];method='v6'
        exact=hyp2f1(3,3,8,z)/504
        f=free[0][18+i];s=free[1][18+i]
        row=dict(z=z,C_point='INCOMPLETE',D3=A,D4=B,D4_method=method,D4_last_shift=delta,
             D_cut1e5=A+B+cut5[0][18+i],D_cut1e5_stat=cut5[1][18+i],
             D_cut1e4=A+B+cut4[0][18+i],D_cut1e4_stat=cut4[1][18+i],
             D5_cut_change=diff[0][18+i],D5_cut_change_stat=diff[1][18+i],
             free=f,free_se=s,free_exact=exact,free_error=f-exact)
        # This is the older point estimate, not the v6 FFf window.
        row['FAf_point_cut_legacy_FFf']=4*row['D_cut1e5']-.5*float(w['FFf_QMC_v2'])
        row['FAf_point_cut_stat']=np.hypot(4*row['D_cut1e5_stat'],.5*float(w['FFf_stat']))
        for k,(m,e) in zip(('c4','c5','c6','mix6'),(cut4,cut5,cut6,mix6)):
            for j,key in enumerate(('window','step_corr','point','aux_null','point2','smooth_null')):
                row[k+'_'+key]=m[i+9*j];row[k+'_'+key+'_se']=e[i+9*j]
        row['D_cut1e6_mixed']=A+B+mix6[0][18+i]
        row['D_cut1e6_mixed_stat']=mix6[1][18+i]
        row['FAf_point_cut1e6_legacy_FFf']=4*row['D_cut1e6_mixed']-.5*float(w['FFf_QMC_v2'])
        row['FAf_point_cut1e6_stat']=np.hypot(4*row['D_cut1e6_mixed_stat'],.5*float(w['FFf_stat']))
        rows.append(row)
    put('v6fixed',rows)
    for row in rows:
        print('z,D5,Derr,D',*[round(row[k],5) for k in ('z','c5_point','c5_point_se','D_cut1e5')])
    for k in ('free','c4','c5','c6','mix6'):
        X=data(k);m,e=stat(X)
        print(k,'rho I0',m[56],e[56],'smooth_null',max(abs(m[45:54]/e[45:54])),'aux_null',max(abs(m[27:36]/e[27:36])))
    print('free max pull',max(abs(r['free_error']/r['free_se']) for r in rows))
if __name__=='__main__':assemble()
