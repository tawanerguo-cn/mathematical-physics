"""Change of convention for FFf and S. Not an independent H5 integral."""
from v20cm4 import read,P,fsum,json
def main():
    h3=float(read('v20hard_c')['decimal']['FFf'])
    t=read('v20cm4')
    h4=t['H4']['FFf']
    m=read('v20cmab_total')
    base=m['terms']['base']
    h=fsum(m['terms']['H_'+k]for k in ('PP','PS','SS'))
    assert abs(h-m['virtual_H'])<1.e-12
    five=m['real_including_mass_conversion']
    shift=fsum((base,h,-h3,-h4))
    value=five+shift
    assert abs(fsum((h3,h4,value))-m['value'])<1.e-11
    s=t['S']
    out=dict(scope='Aggregate reallocations, Born C moment, stripped colours. No new physical term or independent closure test.',
       FFf=dict(source='v20cmab_total.json',base=base,H=h,real_with_mass_conversion=five,
         H3=h3,H4=h4,shift_to_real=shift,H5_by_reallocation=value,complete=m['value'],
         caution='Diagnostic depends on the H4 grid. Use complete alone for the physical total.'),
       S=dict(H4_local=s['local'],H4_global=s['global_control'],change_H4_to_global=s['H4_global_minus_local'],
         change_H5_to_global=s['H5_global_minus_local']))
    (P/'v20cm4_transfer.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(out)
if __name__=='__main__':main()

