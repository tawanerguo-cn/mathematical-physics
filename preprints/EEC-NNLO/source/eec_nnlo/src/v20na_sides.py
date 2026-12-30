"""Three-angle cross checks. Diagnostic shifts use analytic poles only."""
from v20na import *
def side(z,level):
    i=int(4*z)
    rs=read(f'v20na_z{i}_4_{min(level,1)}')
    if level==2:rs['PS']=read(f'v20na_z{i}_4_alt')
    tab=read('v20virt_sides')['summary'][str(z)]
    H4=tab['runs'][min(level,1)]['H4'][1]
    g=read(f'v20nags_{i}_4')
    if level==0:
        third={k:matrix([g['samples'][0][k][x]for x in ['pole','finite']],k)for k in ['GS','SS']}
    else:third={k:np.array(g[k]['coeffs'])for k in ['GS','SS']}
    return assemble(z,H4,arranged(rs,third),rs['S'])
def package():
    data=dict(normalization='Born a^3 dz, FAf stripped. Uncorrected direct sums. See derivations/v20na.md.',
              rows={})
    for z in [.25,.5,.75]:
        if z==.5:
            vals=[half(f'v20na_refine_{x}')for x in [10,12,14,'alt']]
            d=read('v20virt_faf')['max_sum_last_two_cell_changes'][1]
        else:
            vals=[side(z,x)for x in range(3)]
            d=read('v20virt_sides')['summary'][str(z)]['sum_cell_changes'][1]
        a=vals[-1]
        row=dict(best=a,totals=[v['total']for v in vals],
                 PS=[v['real']['PS'][1][-1]for v in vals],
                 delta_errors=[v['delta_pole']for v in vals],
                 nu_errors=[v['nu_error']for v in vals],
                 H4_cell_variation=d)
        data['rows'][str(z)]=row
        print(z,row['totals'],a['nu_error'],a['delta_pole'],a['log_shift_check'][-1],flush=True)
    return data

if __name__=='__main__':
    d=package()
    for file,rows in [('v20na_three',d),('v20na_half',d['rows']['0.5']['best'])]:
        (ROOT/'results'/(file+'.json')).write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n',encoding='utf8')
